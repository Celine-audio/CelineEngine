#pragma once

#include <juce_audio_processors/juce_audio_processors.h>
#include "Components/Components.h"
#include "Solver.h"
#include <array>
#include <unordered_map>
#include <vector>

//==============================================================================
/**
    A modified-nodal-analysis (MNA) circuit solver, built from a netlist of
    named nodes -- the same nodes you would label on a schematic.

    Component descriptors live in the Components folder, the linear algebra in
    Solver.h. Ready-made topologies in Circuits.h are built entirely on this
    class's public interface.

        Circuit circuit;
        circuit.addResistor ("in", "out", 1000.0);
        auto capId = circuit.addCapacitor ("out", "gnd", 100e-9);
        circuit.setInputNode ("in");
        circuit.setOutputNode ("out");
        circuit.prepare (sampleRate);

        circuit.setCapacitance (capId, newValue);   // a knob sweeping cutoff
        float vOut = circuit.process (vIn);

    Nodes and unknowns
    ------------------
    "gnd" is always node 0, implicitly at 0 V. The input node's voltage is
    whatever process() is given -- an ideal source rather than an unknown, which
    keeps the solve small. Every other named node is solved for each sample.

    A voltage source fixes a voltage and lets the circuit decide the current, so
    its branch current becomes an unknown of its own and the system grows by a
    row and a column. That is the "modified" in MNA; see VoltageSource.h. The
    solution vector is the unknown node voltages followed by the source
    currents.

    Capacitors and inductors are discretised with the trapezoidal rule, which
    turns each into a fixed conductance in parallel with a current source
    derived from its own previous voltage and current. Nonlinear devices are
    re-linearised on every Newton iteration.

    What costs what: the DK method
    ------------------------------
    Stamping each device's linearisation into the full n x n matrix and
    re-factorising every Newton iteration works -- it is what the operating
    point solve still does -- but a four-triode preamp is forty-odd nodes, and
    cubing that three times a sample is not a realtime budget.

    The circuit is only nonlinear in a few places. A device touches the rest of
    it through its ports (Ports.h), and a forty-node preamp might have eight.
    Everything between the ports is linear and constant between value changes,
    so eliminate it once. Writing the linear system as

        A z = b - N' i        v = N z + (input coupling)

    with N the port-to-node incidence matrix, z the node voltages and i the port
    currents, substitution gives

        v = vOpen - K i(v),   K = N A^-1 N'

    K is the Thevenin impedance the circuit presents to its own nonlinear ports
    -- m x m, constant until a component value changes. vOpen is what the port
    voltages would be with the devices removed: one triangular solve a sample.
    Newton then runs on m unknowns instead of n:

        F(v) = v - vOpen + K i(v)      J = I + K di/dv

    So the O(n^3) factorisation happens once per knob move rather than three
    times a sample, and each iteration costs m^3 rather than n^3. Per sample:
    one O(n^2) substitution, a few m x m iterations, one O(n*m) update to
    recover the node voltages. Nothing allocates -- prepare() sizes it all.

    A purely linear circuit skips all of it: the factorisation is reused until a
    value changes, so a sample is two triangular substitutions.
*/
class Circuit
{
   public:
    using NodeIndex = CircuitComponents::NodeIndex;
    using ComponentId = CircuitComponents::ComponentId;
    using Potentiometer = CircuitComponents::Potentiometer;
    using Switch = CircuitComponents::Switch;
    using Changeover = CircuitComponents::Changeover;
    using DiodeModel = CircuitComponents::DiodeModel;
    using BjtModel = CircuitComponents::BjtModel;
    using VacuumDiodeModel = CircuitComponents::VacuumDiodeModel;
    using TriodeModel = CircuitComponents::TriodeModel;
    using PentodeModel = CircuitComponents::PentodeModel;
    using JfetModel = CircuitComponents::JfetModel;
    using MosfetModel = CircuitComponents::MosfetModel;
    using OpAmpModel = CircuitComponents::OpAmpModel;
    using PowerAmpModel = CircuitComponents::PowerAmpModel;
    using PowerAmp = CircuitComponents::PowerAmp;
    using OpAmp = CircuitComponents::OpAmp;
    using Winding = CircuitComponents::Winding;
    using Waveform = CircuitComponents::Waveform;

    Circuit();

    //==========================================================================
    // Netlist construction -- passive
    //==========================================================================

    /** Adds a resistor between two named nodes (created on first use). */
    ComponentId addResistor(const juce::String& nodeA, const juce::String& nodeB, double ohms);

    /** Adds a capacitor between two named nodes (created on first use). */
    ComponentId addCapacitor(const juce::String& nodeA, const juce::String& nodeB, double farads);

    /** Adds a polarised capacitor -- an electrolytic -- with `positive` as its
        marked positive terminal.

        Two things separate this from addCapacitor(). Its ESR is non-zero, which
        genuinely changes the response when the part is bypassing a comparable
        resistance. And prepare() checks it isn't reverse-biased at the DC
        operating point, reporting through getReversedCapacitorCount() -- see
        Capacitor.h for why the reversal is reported rather than simulated.

        The default ESR is a rough figure for a small electrolytic. Set it from
        a datasheet if the part is doing anything but coupling. */
    ComponentId addPolarisedCapacitor(const juce::String& positive,
                                      const juce::String& negative,
                                      double farads,
                                      double esrOhms = 1.0);

    /** Adds an inductor between two named nodes (created on first use). */
    ComponentId addInductor(const juce::String& nodeA, const juce::String& nodeB, double henries);

    /** Adds a 3-terminal potentiometer between pin 1, wiper, and pin 3.
        Creates two internal resistors representing the upper and lower legs of the pot. */
    Potentiometer addPotentiometer(const juce::String& pin1,
                                   const juce::String& wiper,
                                   const juce::String& pin3,
                                   double maxOhms,
                                   Potentiometer::Taper taper = Potentiometer::Taper::Linear);

    /** Adds a 2-terminal variable resistor (rheostat) between two named nodes. */
    Potentiometer addVariableResistor(const juce::String& nodeA,
                                      const juce::String& nodeB,
                                      double maxOhms,
                                      double minOhms = 1.0,
                                      Potentiometer::Taper taper = Potentiometer::Taper::Linear);

    /** Adds a voltage-controlled current source: a current between `from` and
        `to` proportional to the voltage across `controlPositive` and
        `controlNegative`. Linear, so it costs nothing per sample. See Vccs.h. */
    ComponentId addVccs(const juce::String& from,
                        const juce::String& to,
                        const juce::String& controlPositive,
                        const juce::String& controlNegative,
                        double transconductance);

    /** Adds a switch between two named nodes -- in series to make or break a
        connection, in parallel to short something out. See Switch.h. */
    Switch addSwitch(const juce::String& nodeA, const juce::String& nodeB, bool initiallyClosed = true);

    /** Adds a changeover (SPDT) switch: `common` connects to one throw or the
        other, never both. Starts on throw A. */
    Changeover addChangeoverSwitch(const juce::String& common,
                                   const juce::String& throwA,
                                   const juce::String& throwB);

    //==========================================================================
    // Netlist construction -- sources
    //==========================================================================

    /** Adds an ideal voltage source holding V(positive) - V(negative) at `volts`.

        A 9 V pedal supply is addVoltageSource ("vcc", "gnd", 9.0). For a
        positive-ground circuit like a germanium fuzz, wire it the other way
        round: addVoltageSource ("gnd", "vee", 9.0).

        Each source adds a row and a column to the system -- see the class notes
        above and VoltageSource.h. */
    ComponentId addVoltageSource(const juce::String& positive, const juce::String& negative, double volts);

    /** Adds a sinusoidal source -- a mains transformer secondary, the thing a
        rectifier turns into a supply. `amplitude` is peak volts, not RMS, so a
        325 V peak winding is a 230 V RMS one.

        It starts at its peak, and the DC operating point is solved there. That
        isn't the true DC state, but it puts the reservoir capacitor straight
        onto roughly the voltage it charges to, so playback starts with the rail
        up instead of spending the first tenth of a second getting there -- and
        since the wave starts where it was solved, the first sample follows on
        from the bias point without a step. */
    ComponentId addAcVoltageSource(const juce::String& positive,
                                   const juce::String& negative,
                                   double amplitude,
                                   double frequency,
                                   double dcOffset = 0.0);

    /** Adds a low-frequency oscillator: V(positive) - V(negative) swings
        `amplitude` peak volts either side of zero at `frequency` hz, as a sine,
        a triangle or a square (see Waveform for how the shapes line up).

        Unlike addAcVoltageSource(), the bias point is solved at the value the
        oscillator starts from -- 0 V for the sine and triangle, the high side
        for the square -- so the first sample follows on from the operating
        point instead of stepping away from it. */
    ComponentId addLfoSource(const juce::String& positive,
                             const juce::String& negative,
                             double amplitude,
                             double frequency,
                             Waveform waveform);

    /** Adds an ideal current source driving `amps` through itself from `from`
        to `to`, so out of `to` into the circuit -- SPICE's `I from to amps`.
        It adds no row to the system: a constant current is the right-hand side
        of a node equation already. See CurrentSource.h. */
    ComponentId addCurrentSource(const juce::String& from, const juce::String& to, double amps);

    //==========================================================================
    // Netlist construction -- semiconductors
    //==========================================================================

    /** Adds a diode conducting from `anode` to `cathode`.

        `seriesCount` stacks that many identical diodes in series, which raises
        the clipping threshold proportionally without adding nodes to the solve.

        A model with a series resistance gets it on an internal node, one with
        a guard ring gets a second junction across the terminals, and one with
        a junction capacitance gets a capacitor -- all scaled for the stack.
        Those are topology: setDiodeModel() changes the junction, not them. */
    ComponentId addDiode(const juce::String& anode,
                         const juce::String& cathode,
                         const DiodeModel& model = DiodeModel::silicon(),
                         int seriesCount = 1);

    /** Adds a bipolar transistor. The model carries its own polarity, so an NPN
        and a PNP are wired up identically -- base to base, collector to
        collector -- and the model decides which way the currents run.

        Any junction capacitances the model carries (capBaseEmitter /
        capBaseCollector) are wired in here, as a valve's interelectrode
        capacitance is: a zero field means none is added.

        A model flagged `darlington` is built as two transistors on an internal
        node, and the id returned is the first; setTransistorModel() on it
        moves both. */
    ComponentId addTransistor(const juce::String& base,
                              const juce::String& collector,
                              const juce::String& emitter,
                              const BjtModel& model = BjtModel::npnSilicon());

    /** Adds a JFET. The model carries its channel type, so an N-channel and a
        P-channel part are wired identically. */
    ComponentId addJfet(const juce::String& drain,
                        const juce::String& gate,
                        const juce::String& source,
                        const JfetModel& model = JfetModel::j201());

    /** Adds an enhancement MOSFET, source tied to body. The model carries its
        channel type, so an N-channel and a P-channel part are wired
        identically. Any gate capacitances the model carries are wired in here,
        as a transistor's junction capacitances are. */
    ComponentId addMosfet(const juce::String& drain,
                          const juce::String& gate,
                          const juce::String& source,
                          const MosfetModel& model = MosfetModel::n2N7000());

    /** Adds an ideal op-amp: forces its inputs equal and sources whatever output
        current that takes. One matrix row and nothing else -- no internal nodes,
        no clipping, no bandwidth. See IdealOpAmp.h for when to prefer it over
        the macro model. */
    ComponentId addIdealOpAmp(const juce::String& inPlus,
                              const juce::String& inMinus,
                              const juce::String& output);

    /** One winding of a transformer, as given to addTransformer(). */
    struct WindingSpec
    {
        juce::String a, b;
        double turns;
    };

    /** Adds an ideal transformer. Windings are given as {nodeA, nodeB, turns};
        only the ratios between the turns counts matter, so 1:1 and 100:100 are
        the same transformer.

        An ideal transformer passes DC, which a real one cannot -- put an
        inductor across the primary for the magnetising inductance and the DC
        goes away along with it. See Transformer.h. */
    ComponentId addTransformer(const std::vector<WindingSpec>& windings);

    /** A transformer with a centre-tapped secondary, as a push-pull output stage
        or a full-wave valve rectifier needs. The two halves share one core, so
        this is a single three-winding transformer rather than two of them. */
    ComponentId addCenterTapTransformer(const juce::String& primaryA,
                                        const juce::String& primaryB,
                                        const juce::String& secondaryA,
                                        const juce::String& centerTap,
                                        const juce::String& secondaryB,
                                        double primaryTurns,
                                        double secondaryTurns);

    /** Adds an op-amp, built from primitives rather than as a device of its own
        -- see OpAmp.h. Returns the handles to its parts, mostly so the clamp
        diodes can be reached.

        Each op-amp creates one internal node named after `name`, which must
        therefore be unique within the circuit. Its supply rails are *not*
        per-op-amp: op-amps whose model puts a rail at the same voltage share
        one node and one source for it, as they share a supply on a real board.
        Two op-amps of the same type on the same battery therefore cost far less
        than twice one. */
    OpAmp addOpAmp(const juce::String& name,
                   const juce::String& inPlus,
                   const juce::String& inMinus,
                   const juce::String& output,
                   const OpAmpModel& model = OpAmpModel::tl072());

    /** Adds an LM386-style power amplifier, built from primitives as the
        op-amp is -- see PowerAmp.h. `gainA` and `gainB` are its pins 1 and 8:
        leave them unconnected for a gain of 20, put a capacitor between them
        for 200. Internal nodes are named after `name`, which must be unique
        within the circuit; the supply rail is shared with any op-amp or power
        amp on the same voltage. */
    PowerAmp addPowerAmp(const juce::String& name,
                         const juce::String& inPlus,
                         const juce::String& inMinus,
                         const juce::String& output,
                         const juce::String& gainA,
                         const juce::String& gainB,
                         const PowerAmpModel& model = PowerAmpModel::lm386());

    //==========================================================================
    // Netlist construction -- valves
    //==========================================================================

    /** Adds a rectifier valve conducting from plate to cathode. Use an ordinary
        addDiode() instead to model a solid-state rectifier; the difference in
        how much the supply sags is the point of choosing between them. */
    ComponentId addVacuumDiode(const juce::String& plate,
                               const juce::String& cathode,
                               const VacuumDiodeModel& model = VacuumDiodeModel::gz34());

    /** Wires a valve's interelectrode capacitance between terminals it already
        has. Called by addTriode() and addPentode(); zero values are skipped. */
    void addInterelectrodeCapacitance(const juce::String& grid,
                                      const juce::String& plate,
                                      const juce::String& cathode,
                                      double gridToCathode,
                                      double gridToPlate,
                                      double plateToCathode);

    /** Adds a triode. Its interelectrode capacitance comes with it -- see
        TriodeModel -- so the Miller effect is present without the netlist
        having to add anything. */
    ComponentId addTriode(const juce::String& plate,
                          const juce::String& grid,
                          const juce::String& cathode,
                          const TriodeModel& model = TriodeModel::ecc83());

    /** Adds a pentode. Strap `screen` to the same node as `plate` for the
        triode-mode wiring some amps offer as a switch. */
    ComponentId addPentode(const juce::String& plate,
                           const juce::String& screen,
                           const juce::String& grid,
                           const juce::String& cathode,
                           const PentodeModel& model = PentodeModel::el34());

    //==========================================================================
    // Runtime component-value updates
    //==========================================================================

    void setResistance(ComponentId id, double ohms);
    void setCapacitance(ComponentId id, double farads);
    void setInductance(ComponentId id, double henries);

    /** Changes a supply voltage -- a sagging battery, a bias trim. */
    void setVoltage(ComponentId id, double volts);

    /** Swaps a diode's model at runtime -- e.g. a silicon/germanium/LED selector. */
    void setDiodeModel(ComponentId id, const DiodeModel& model, int seriesCount = 1);

    /** Swaps a transistor's model at runtime -- e.g. a gain-selection knob that
        picks a different forwardBeta.

        DC parameters only, effectively: junction capacitances are topology,
        wired by addTransistor() from the model it was given, and swapping the
        model here does not re-wire them. The Early voltage and everything else
        take effect immediately. */
    void setTransistorModel(ComponentId id, const BjtModel& model);

    //==========================================================================
    // I/O node designation
    //==========================================================================

    /** The node driven directly by process()'s input -- treated as a known
        voltage source, not an unknown, so it must be named here (and will
        be created if it hasn't been referenced by a component yet). */
    void setInputNode(const juce::String& node);

    /** Which node's solved voltage process() returns. */
    void setOutputNode(const juce::String& node);


    /** Subtracts a fixed offset from the returned output.

        A biased stage sits at some DC operating point, so its output node rests
        volts above ground rather than at zero. Call this after prepare() with
        no argument and it uses the operating point it just solved, which is the
        DC-blocking capacitor every real pedal has on its output, without the
        extra node. */
    void setOutputOffsetToOperatingPoint();

    //==========================================================================
    // Lifetime
    //==========================================================================

    /** Call once the full netlist is defined and whenever the sample rate changes.
        Allocates every buffer process() needs, so it must not be called from the
        audio thread. */
    void prepare(double sampleRate);

    /** Clears all reactive state and re-solves the DC operating point. */
    void reset();

    /** Real-time-safe reset to the cached DC operating point solved during prepare().
        Restores capacitor/inductor/port state in O(N) without running Newton or
        allocating. Falls back to clearState() if no operating point has been cached. */
    void resetToOperatingPoint() noexcept;

    /** Per-instance fast-math setting. Overrides the process-wide FastMath flag while
        this circuit solves or processes samples, so multiple instances stay isolated. */
    void setFastMath(bool shouldUseFastMath) noexcept
    {
        fastMathMode = shouldUseFastMath ? 1 : 0;
        invalidatePortLinearisation();
    }

    //==========================================================================
    // Per-sample processing
    //==========================================================================

    float process(float vIn);

    /** Processes a block in place -- just a convenience wrapper around process(). */
    void process(float* samples, int numSamples);

    //==========================================================================
    // Diagnostics (not for the audio thread)
    //==========================================================================

    /** True if the netlist contains anything needing Newton iteration. */
    bool isNonlinear() const noexcept { return portCount > 0; }

    /** Total unknowns: node voltages plus voltage-source branch currents. */
    int getSystemSize() const noexcept { return systemSize; }

    /** Nonlinear ports -- the size of the system Newton actually iterates on
        under DK. See the DK notes above. */
    int getPortCount() const noexcept { return portCount; }

    /** How many scalars the per-sample right-hand side is a sum over -- the input,
        every capacitor and inductor, every source -- when it is solved as a sum of
        precomputed columns; 0 for a circuit whose solver builds it (full Newton). */
    int getLinearTermCount() const noexcept { return linearTermCount; }

    //==========================================================================
    // Solver strategy
    //==========================================================================

    /**
        How the per-sample nonlinear solve is done.

        DK is a win when the ports are few compared to the nodes, which is the
        case that matters: a preamp is mostly linear plumbing between a handful
        of valves. It is a loss when they aren't. A shunt diode clipper has one
        unknown node and two ports, so DK's reduced system is *larger* than the
        one it replaces, and it pays the elimination cost for nothing.

        Auto picks per circuit, at prepare() time, and is almost always what you
        want. The explicit settings exist to benchmark one against the other and
        to check they agree.
    */
    enum class SolverStrategy
    {
        Auto,
        DiscreteK,  // eliminate the linear part, iterate on the ports
        FullNewton, // stamp devices into the whole matrix, re-factorise each iteration
    };

    /** Must be called before prepare(); the choice is acted on there. */
    void setSolverStrategy(SolverStrategy strategy) noexcept { requestedStrategy = strategy; }

    /**
        Whether each Newton step is solved through the device current rows
        that matter rather than through the whole port Jacobian.

        J = I + K di/dv, and di/dv is block diagonal: one small block per
        device, one row per port current. A row whose current barely moves
        with its voltages -- a valve grid that is not conducting, a junction
        that is off -- adds next to nothing to J, and with k rows left the step
        can be had from a k x k system instead of the m x m one, by Woodbury.
        On a valve amp that is a factorisation about a third the size.

        Not an approximation anyone can hear: a row is dropped only when
        nothing it adds to J reaches a millionth of J's unit diagonal, so each
        step is still Newton's, converging quadratically to the same root.
        Measured against the full step: within -143 dB, the same iteration
        count to the sample, and 29-35% less CPU on the valve amps and preamps
        (a full four-stage VH4 included). Where most rows matter --
        transistors, whose junctions all conduct -- it takes the full step, and
        the row test costs within the noise (+-2% on two pedals).

        Always on in the plugin. The switch is here so that a test can hold it
        to the full step it replaces.
    */
    void setReducedNewtonStep(bool shouldReduce) noexcept { reduceNewtonStep = shouldReduce; }

    /** Whether a sample's first Newton iteration may reuse the device
        linearisation the previous sample ended on, when it starts from the
        same port voltages (see "Linearisation cache" below). It is the
        evaluation it replaces, to the bit. Always on in the plugin; the switch
        is here so that a test can hold it to that. */
    void setLinearisationCache(bool shouldReuse) noexcept
    {
        reuseLinearisation = shouldReuse;
        invalidatePortLinearisation();
    }

    /** The current rows the reduced steps kept, summed over the last processed
        sample; zero when every step took the full one. */
    int getLastActiveRowCount() const noexcept { return lastActiveRowCount; }

    /**
        How precisely Newton has to settle before it stops, and so how many
        iterations a sample costs.

        Newton is stopped once no port voltage moves by more than
        `absolute + relative * |voltage|`. Tightening that buys accuracy nobody
        can hear; loosening it buys CPU. The defaults are set at the resolution
        of the float the result is rounded into -- about 7 significant digits --
        so they're as tight as can possibly matter.

        On a valve circuit the relative term is what bites, because plate
        voltages are hundreds of volts and the tolerance scales with them. A
        preamp whose output swings 30 V and is then scaled to full scale turns
        a relative tolerance of 1e-6 into roughly -100 dBFS of error, and 1e-4
        into roughly -60 dBFS. Somewhere between is a good trade; measure before
        choosing, because it depends on how much gain follows.

        Safe to change at any time -- it only affects when the loop stops. */
    void setConvergenceTolerance(double absolute, double relative) noexcept
    {
        convergenceAbsTolerance = absolute;
        convergenceRelTolerance = relative;
    }

    /** Which strategy prepare() settled on. */
    SolverStrategy getSolverStrategy() const noexcept { return activeStrategy; }

    /** Just the unknown node voltages, excluding source branch currents. */
    int getNumUnknowns() const noexcept { return numNodeUnknowns; }

    /** Newton iterations the last processed sample took (1 for a linear circuit). */
    int getLastIterationCount() const noexcept { return lastIterationCount; }

    /** Counts samples since prepare() where Newton hit the iteration limit without
        converging. Should stay at zero; a non-zero value means the circuit is
        being pushed somewhere the solver struggles with. Each such sample is
        held: the output repeats the one before and the circuit's state does
        not move, rather than taking whatever Newton had when it gave up. */
    int getNonConvergenceCount() const noexcept { return nonConvergenceCount; }

    /** True if the per-sample matrix factorised.

        Separate from foundOperatingPoint(), and it has to be: the DC system and
        the cached per-sample system are different matrices, so a circuit can
        settle on a perfectly sensible bias point and still leave the per-sample
        one singular. When that happens process() returns 0 for every sample --
        so this is the difference between a circuit that is quiet and a circuit
        that is broken. */
    bool hasUsableFactorisation() const noexcept { return factorisationValid; }

    /** True if prepare() managed to find a DC operating point. A false here means
        the bias network doesn't resolve -- usually a wiring mistake. */
    bool foundOperatingPoint() const noexcept { return operatingPointConverged; }

    /** How many polarised capacitors sit reverse-biased at the DC operating
        point, which on real hardware is the part that leaks, heats and
        eventually vents. Anything above zero is a netlist wired backwards --
        swap that capacitor's terminals. Recomputed by every reset(). */
    int getReversedCapacitorCount() const noexcept { return reversedCapacitorCount; }

    /** The solved voltage at any named node, for testing and metering.

        This hashes the string and probes a map, so it is fine per rebuild and
        wrong per sample. Anything reading a node every sample -- a scope, a
        current readout -- should resolve the name once with getNodeIndex() and
        use the overload below. */
    double getNodeVoltage(const juce::String& node) const;

    /** The index a node name resolves to, or -1 if the netlist has no such node.

        Stable for the lifetime of the netlist: nodes are only ever appended, by
        getOrCreateNode(), and never renumbered. So a caller that resolves its
        names when the circuit is built can hold the indices until the next
        build without re-checking them. */
    NodeIndex getNodeIndex(const juce::String& node) const;

    /** The solved voltage at an already-resolved node -- two array loads and no
        hashing, which is what makes it safe to call per sample.

        A negative index reads 0 V, so an unresolved probe reads as ground
        rather than needing a branch at every call site. */
    double getNodeVoltage(NodeIndex node) const noexcept
    {
        return node >= 0 && static_cast<size_t>(node) < nodeVoltage.size()
                 ? nodeVoltage[static_cast<size_t>(node)]
                 : 0.0;
    }

    /** The solved branch current through a voltage source, in amps, flowing into
        its positive terminal -- so a supply powering a circuit reads negative. */
    double getSourceCurrent(ComponentId id) const;

    /** The solved current through one winding of a transformer, amps, flowing
        into that winding's first terminal. */
    double getWindingCurrent(ComponentId transformer, int winding) const;

    /** The current into each terminal of a nonlinear device, amps, at the node
        voltages the circuit holds now: after reset(), the bias point.

        Read off the device itself, its model evaluated at those voltages through
        the same linearise() the solver calls, so it is exact whatever the
        terminal is wired to -- where Kirchhoff's law at a node knows a current
        only when it knows every other one there. In the order the add function
        takes the terminals (`count` of them), positive flowing in: an NPN in its
        active region reads its base and collector positive and its emitter
        negative, and the terminals sum to zero.

        The whole part, however it was built: a Darlington's two halves, a
        diode's guard ring, a diode's stored charge left out (none flows at DC).
        Off the audio path -- it evaluates the model, and is for metering a
        solved circuit, not for per-sample use. Op-amps and the power amp are
        assembled from parts rather than devices, and have no such reading. */
    struct TerminalCurrents
    {
        std::array<double, CircuitComponents::maxPortsPerDevice> into {};
        int count = 0;
    };

    TerminalCurrents getDiodeCurrents(ComponentId) const;       // anode, cathode
    TerminalCurrents getTransistorCurrents(ComponentId) const;  // base, collector, emitter
    TerminalCurrents getJfetCurrents(ComponentId) const;        // drain, gate, source
    TerminalCurrents getMosfetCurrents(ComponentId) const;      // drain, gate, source
    TerminalCurrents getVacuumDiodeCurrents(ComponentId) const; // plate, cathode
    TerminalCurrents getTriodeCurrents(ComponentId) const;      // plate, grid, cathode
    TerminalCurrents getPentodeCurrents(ComponentId) const;     // plate, screen, grid, cathode

   private:
    //==========================================================================
    // Internal types
    //==========================================================================
    using Resistor = CircuitComponents::Resistor;
    using Capacitor = CircuitComponents::Capacitor;
    using Inductor = CircuitComponents::Inductor;
    using Diode = CircuitComponents::Diode;
    using Bjt = CircuitComponents::Bjt;
    using VacuumDiode = CircuitComponents::VacuumDiode;
    using Triode = CircuitComponents::Triode;
    using Pentode = CircuitComponents::Pentode;
    using Jfet = CircuitComponents::Jfet;
    using Mosfet = CircuitComponents::Mosfet;
    using Vccs = CircuitComponents::Vccs;
    using DifferentialPair = CircuitComponents::DifferentialPair;
    using IdealOpAmp = CircuitComponents::IdealOpAmp;
    using Transformer = CircuitComponents::Transformer;
    using VoltageSource = CircuitComponents::VoltageSource;
    using CurrentSource = CircuitComponents::CurrentSource;

    //==========================================================================
    // Newton-Raphson tuning
    //==========================================================================

    // Defaults chosen by measurement, not by caution. Newton converges
    // quadratically, so the size of its last step badly overstates how much
    // error is left -- a relative tolerance of 1e-4 leaves the three-stage preamp
    // 140 dB below peak while costing a fifth fewer iterations than 1e-6 did.
    // See setConvergenceTolerance().
    double convergenceAbsTolerance = 1.0e-5;
    double convergenceRelTolerance = 1.0e-4;

    /** Iterations a sample gets before it falls back on continuation, and
        each continuation sub-step's own allowance. See solveWithDk().

        The first is set above what any sheet that always converged was ever
        measured to need (25), so those sheets never reach continuation and
        render bit-for-bit as before; only samples that used to fail take the
        new path. */
    static constexpr int firstAttemptIterations = 32;
    static constexpr int continuationIterations = 24;

    /** The reduced step's line: a current row stays when what it adds to some
        entry of J reaches this, against J's unit diagonal. Rows split cleanly
        either side of it on valve sheets: on the full VH4 every line from 1e-6
        to 1e-2 keeps the same 16.6-16.7 rows of 28, while 1e-9 keeps 27 -- a
        grid that is off adds somewhere in between. See setReducedNewtonStep(). */
    static constexpr double activeRowThreshold = 1.0e-6;

    /** Continuation's limits: the smallest sub-step it will try, as a
        fraction of the whole sample, and the iterations it may spend in all
        before giving the sample up. The budget is the one meant to bind: it
        keeps one pathological sample from costing a block. The floor sits far
        below any step yet needed -- a squared-off edge through four stages
        needed sub-steps of about 1/1600 of a sample, past the 1/1024 this
        once stopped at. */
    static constexpr double minContinuationStride = 1.0 / 1048576.0; // 2^-20
    static constexpr int continuationBudget = 960;

    /** How often a run of held samples tries continuation again. A sample
        that fails straight after one that was held goes without it: the run
        is a part of the circuit's travel the solver cannot follow (an op-amp
        comparator's flip, which continuation cannot walk across either), and
        spending the whole budget on every sample of it cost 3.9 s per second
        of audio on one op-amp -- an overrun the host plays as break-up, where
        holding costs a repeated sample. Every this-many held samples in a row
        get the full attempt again, so a run that continuation could end is
        ended within a millisecond at 48 kHz. A failure after a sample that
        converged always gets it, so a sheet that never holds -- every one
        continuation was built for -- renders exactly as before. */
    static constexpr int heldRetryInterval = 32;

    /** Passes settleLimiters() may take. A plate's limiter moves 100 V a
        pass and a junction's a few tenths of a volt near its knee, so a
        handful is typical; this is a backstop. */
    static constexpr int maxLimiterSettlingPasses = 64;

    /** Iteration cap for full Newton (small sheets and the operating-point
        solve). The DK path uses firstAttemptIterations and continuation instead.
        Around three is typical thanks to warm starting, so hitting this means
        something has gone badly non-smooth. */
    static constexpr int maxNewtonIterations = 64;

    /** How many steps the operating-point solve ramps the supplies over if it
        can't find the bias point in one go. See solveOperatingPoint(). */
    static constexpr int sourceSteppingSteps = 16;

    /** How far a polarised capacitor may sit the wrong way round at the DC
        operating point before it's called a wiring error. Real electrolytics
        shrug off a few tenths of a volt; this is loose enough not to fire on
        one that legitimately rests at zero. */
    static constexpr double reverseBiasTolerance = 0.1;

    //==========================================================================
    // Node management
    //==========================================================================
    static constexpr NodeIndex groundIndex = 0;

    NodeIndex getOrCreateNode(const juce::String& name);

    /** A fixed voltage against ground, shared by every op-amp and power amp
        that asks for the same one -- see addOpAmp(). Returns the node's name. */
    juce::String sharedRail(double volts);
    int rowOf(NodeIndex n) const noexcept { return rowOfNode[static_cast<size_t>(n)]; }

    //==========================================================================
    // Stamping
    //==========================================================================

    /** Rebuilds the cached linear matrix and its known-node coupling terms, and
        re-factorises if the circuit is linear. Cheap enough to run per block. */
    void rebuildLinearSystem();

    /** Everything that stamps identically into the per-sample system and the DC
        one: resistors, controlled sources, ideal op-amps, transformers, and a
        voltage source's +/-1 pattern.

        `knownNodeTerm(row, node, coefficient)` receives every contribution from
        a terminal whose voltage isn't an unknown, meaning "add
        coefficient * V(node) to this row's right-hand side". That callback is
        the only thing the two systems disagree about, so parameterising on it
        is what lets them share one description of the circuit instead of two
        that have to be kept identical by hand. See EngineSolve.cpp. */
    template <typename KnownNodeTerm>
    void stampTopology(double* matrix, KnownNodeTerm knownNodeTerm) noexcept;

    /** Stamps a conductance between two nodes, routing any known-voltage
        terminal through `knownNodeTerm` as above. */
    template <typename KnownNodeTerm>
    void stampConductance(double* matrix, NodeIndex a, NodeIndex b, double g, KnownNodeTerm knownNodeTerm) noexcept;

    /** Stamps a companion current source whose element current obeys
        i = g*v - ieq, flowing from a to b. */
    void stampCurrentSource(double* rhsVector, NodeIndex a, NodeIndex b, double ieq) noexcept;

    /** Fills `rhs` with everything that doesn't depend on the unknowns: the
        known-node coupling, the source voltages and the reactive companion
        sources. */
    void buildRightHandSide(double vIn) noexcept;

    /** A source's voltage right now, DC plus whatever its waveform is doing. */
    double sourceVoltage(const VoltageSource& source) const noexcept;

    /** A varying source's step, in turns a sample: see VoltageSource::turnsPerSample. */
    static double turnsPerSampleAt(double frequency, double timestep) noexcept;

    ComponentId addVaryingSource(const juce::String& positive,
                                 const juce::String& negative,
                                 double volts,
                                 double amplitude,
                                 double frequency,
                                 Waveform waveform,
                                 double startTurn);

    /** Copies a solved vector back into nodeVoltage and the source currents.
        With `checkConvergence` it also returns whether every node stayed inside
        the tolerance; the DK path passes false, since it judges convergence on
        the ports instead and the per-node test would be wasted work. */
    bool writeBackSolution(bool checkConvergence = true) noexcept;

    //==========================================================================
    // Nonlinear ports
    //==========================================================================

    /** Calls `fn` on every nonlinear device in the circuit, in the one order
        that defines how ports are laid out. Everything that walks the port list
        in step -- building it, limiting voltages, linearising -- goes through
        here, so the order can't drift between them. */
    template <typename Fn>
    void forEachNonlinearDevice(Fn fn);

    /** Collects every device's ports into one flat list and caches the row each
        port terminal maps to. Called from prepare(). */
    void buildPortList();

    /** Runs every device's voltage limiter over `portVoltage`, returning true if
        any of them had to damp the step. */
    bool limitPortVoltages() noexcept;

    /** Sets portVoltage to `target` and moves every device's step-limiter
        memory there, so Newton can restart from a known point. See
        EngineSolve.cpp. */
    void settleLimiters(const std::vector<double>& target) noexcept;

    /** Linearises every device about `portVoltage`, filling portCurrent and the
        block-diagonal portJacobian. */
    void linearisePorts() noexcept;

    /** Stamps the linearised devices into a full n x n system. Only the
        operating-point solve needs this; the per-sample path uses DK instead. */
    void stampPorts(double* matrix, double* rhsVector) noexcept;

    /** Reads port voltages straight off the node voltages, for seeding Newton. */
    void readPortVoltagesFromNodes() noexcept;

    //==========================================================================
    // Solving
    //==========================================================================

    /** Precomputes the DK transfer matrix W = A^-1 N' and impedance K = N W.
        O(n^2) per port, done once whenever the linear system changes. */
    void precomputeDkSystem();

    //==========================================================================
    // The per-sample right-hand side, as a weighted sum of precomputed columns
    //==========================================================================

    /** The right-hand side of a sample is affine in a handful of scalars: vIn
        times the input coupling, each capacitor's and inductor's companion source
        times its +/-1 stamp, each supply's voltage on its branch row. So A^-1 b is
        the same weighted sum of the solved stamps, and each stamp is solved once,
        whenever the linear system changes, beside the factorisation. A sample is
        then one dense product (solveLinearTerms()) rather than building b and two
        triangular substitutions.

        The terms are laid out by kind, always in this order: the input, every
        capacitor, every inductor, every voltage source -- buildRightHandSide()'s
        order. precomputeLinearTermColumns() and buildLinearCoefficients() both
        walk it, and the full-Newton path still builds b itself, so the two
        statements of the right-hand side must agree: "The precomputed right-hand
        side matches the one full Newton builds" in Céline's
        tests/CelineEngine.cpp holds them together.

        Only the linear and DK paths read the columns (usesLinearTerms()); full
        Newton has none, so a knob move there does not pay for them. */
    int linearTermCount = 0;

    /** A^-1 times each term's stamp, one column of n per term, contiguous. */
    std::vector<double> linearTermColumns;

    /** What each term is worth this sample: vIn, a companion source, a supply. */
    std::vector<double> linearTermCoefficient;

    /** Whether this circuit's per-sample solve takes its right-hand side as a sum
        of precomputed columns: the purely linear path and DK. Full Newton builds
        b itself. Fixed at prepare(), where the strategy is chosen. */
    bool usesLinearTerms() const noexcept { return portCount == 0 || activeStrategy == SolverStrategy::DiscreteK; }

    /** Sizes the terms, or empties them when usesLinearTerms() is false. Called
        from prepare(), once the netlist and the strategy are final. */
    void buildLinearTerms();

    /** Solves every term's stamp through the factorised system. Called whenever
        the system changes. */
    void precomputeLinearTermColumns();

    /** Fills the per-sample coefficients, in the terms' order. */
    void buildLinearCoefficients(double vIn) noexcept;

    /** `out` = A^-1 b, as the columns weighted by this sample's coefficients.
        Nothing iterates. */
    void solveLinearTerms(double* out) noexcept;

    /** The per-sample path: one linear solve for vOpen, Newton on the m ports,
        then recover the node voltages. Returns false if Newton gave up, having
        written nothing and put the ports back where the sample began. */
    bool solveWithDk(double vIn) noexcept;

    /** Newton on the port voltages against the current portOpenVoltage, from
        whatever portVoltage holds. Adds the iterations it used to
        `iterations`; returns whether it converged within `maxIterations`. */
    bool newtonOnPorts(int maxIterations, int& iterations) noexcept;

    /** F(v) = v - vOpen + K i(v) into portResidual, at the current port voltages
        and currents. */
    void computePortResidual() noexcept;

    /** Replaces portResidual with Newton's step, J step = residual: reduced when
        few enough rows matter, the full m x m otherwise. False when the system is
        singular. When `tryReuseFactorisation` is true, reuses the cached reduced
        LU factorisation from the previous iteration (Shamanskii polishing) if valid. */
    bool solveNewtonStep(bool tryReuseFactorisation = false) noexcept;

    /** The full step: builds J = I + K di/dv and solves it. False when singular. */
    bool solveFullNewtonStep() noexcept;

    /** One Newton step through the current rows that matter, by Woodbury: the
        step replaces portResidual. 1 when it was taken, 0 when so many rows
        matter that the full step is cheaper, -1 when the system is singular.
        See setReducedNewtonStep(). */
    int solveReducedNewtonStep(bool tryReuseFactorisation = false) noexcept;

    /** Applies step = r - K_a z into portResidual (four columns at a time). */
    void applyReducedNewtonBackSubstitute(int k) noexcept;

    /** The full-matrix Newton, stamping devices into the whole n x n system and
        re-factorising each iteration. Slower than DK and only used for the
        operating point, where the matrix is the DC one and it runs once. */
    bool runFullNewton(const double* baseMatrix, const double* baseRhs) noexcept;

    /** Builds the DC system: capacitors open, inductors shorted, supplies scaled
        by `sourceScale`, plus a gmin path from every node to ground so nodes
        reachable only through capacitors don't leave the matrix singular. */
    void buildDcSystem(double sourceScale) noexcept;

    /** Solves the circuit's DC operating point with no input signal and seeds the
        reactive state from it, so playback starts from the steady state the
        circuit would settle into rather than from an arbitrary zero. */
    void solveOperatingPoint() noexcept;

    /** Rolls capacitor/inductor companion state forward using the voltages just solved. */
    void updateReactiveState() noexcept;

    /** Moves the AC sources on by one sample: what time does to the circuit
        even when a sample is held. Part of updateReactiveState(). */
    void advanceSources() noexcept;

    /** Zeroes reactive and Newton state without solving an operating point. */
    void clearState() noexcept;

    //==========================================================================
    // Netlist
    //==========================================================================
    std::unordered_map<juce::String, NodeIndex> nodeIndices;
    std::vector<Resistor> resistors;
    std::vector<Capacitor> capacitors;
    std::vector<Inductor> inductors;
    std::vector<Diode> diodes;
    std::vector<Bjt> transistors;
    std::vector<VacuumDiode> vacuumDiodes;
    std::vector<Triode> triodes;
    std::vector<Pentode> pentodes;
    std::vector<Jfet> jfets;
    std::vector<Mosfet> mosfets;
    std::vector<Vccs> transconductances;
    std::vector<DifferentialPair> differentialPairs;
    std::vector<IdealOpAmp> idealOpAmps;
    std::vector<Transformer> transformers;
    std::vector<VoltageSource> voltageSources;
    std::vector<CurrentSource> currentSources;

    NodeIndex inputIndex = -1;
    NodeIndex outputIndex = -1;
    double outputOffset = 0.0;
    double dt = 1.0 / 44100.0;

    //==========================================================================
    // Solver state, all sized in prepare()
    //==========================================================================
    CelineEngine::DenseSolver solver;

    std::vector<int> rowOfNode;       // node index -> row, or -1 if its voltage is known
    std::vector<NodeIndex> nodeOfRow; // the inverse mapping, for writing solutions back
    int numNodeUnknowns = 0; // unknown node voltages

    int systemSize = 0; // numNodeUnknowns plus every constraint row below

    // Where each kind of constraint row starts. Voltage sources take one row
    // each, ideal op-amps one, and transformers one per winding.
    int idealOpAmpRowOffset = 0;
    int transformerRowOffset = 0;

    std::vector<double> linearMatrix;  // cached stamps of every linear component
    std::vector<double> inputCoupling; // per row: multiply by vIn for its RHS contribution
    std::vector<double> rhs;           // per-sample right-hand side
    std::vector<double> work;          // scratch the solver overwrites with the solution
    std::vector<double> nodeVoltage;   // per node, known nodes included
    std::vector<double> heldNodeVoltage; // full Newton: the nodes as the sample began, to hold a failed one
    std::vector<double> dcMatrix;      // DC operating-point system, built by buildDcSystem()
    std::vector<double> dcRhs;

    /** The non-zero entries of inputCoupling, as (row, coefficient). The input
        reaches one or two rows of however many the circuit has, so the
        per-sample right-hand side walks these rather than the whole vector. */
    struct InputCouplingTerm
    {
        int row;
        double coefficient;
    };

    std::vector<InputCouplingTerm> inputCouplingRows;

    //==========================================================================
    // Nonlinear port system, sized in prepare()
    //==========================================================================
    std::vector<CircuitComponents::Port> ports;

    /** Where each device's ports start and how many it has. A device's ports
        interact only with each other, so its Jacobian is one square block on the
        diagonal and everything off it is structurally zero. Both the stamping
        and the DK matrix product walk these blocks rather than the full m x m,
        which is the difference between O(m^2) and O(m * blocksize) work. */
    std::vector<std::pair<int, int>> deviceBlocks;

    std::vector<int> portRowA, portRowB;   // row of each terminal, or -1 if its voltage is known
    std::vector<double> portInputCoupling; // +1/-1/0: how much of vIn lands on this port directly
    int portCount = 0;

    std::vector<double> portVoltage;     // v -- what Newton iterates on
    std::vector<double> portVoltageStart;     // v as the sample began: the last sample's answer
    std::vector<double> portOpenTarget;       // this sample's vOpen, kept while continuation walks to it
    std::vector<double> portOpenStart;        // the vOpen that portVoltageStart solves exactly
    std::vector<double> portVoltageReached;   // v at the furthest continuation sub-step that converged
    std::vector<double> portCurrent;     // i(v)
    std::vector<double> portOpenVoltage; // vOpen -- port voltages with the devices removed
    std::vector<double> portJacobian;    // di/dv, block diagonal, stored m x m
    std::vector<double> portResidual;    // F(v)
    std::vector<double> portJacobianColumn; // scratch: one column of J while it is built

    //==========================================================================
    // DK precomputation, valid until the linear system changes
    //==========================================================================
    std::vector<double> portTransfer;      // W = A^-1 N', n x m, column major
    std::vector<double> portImpedance;     // K = N W, m x m
    std::vector<double> portImpedanceByColumn; // K again, column major, for the residual
    std::vector<double> linearSolution;    // z with the nonlinear devices removed
    CelineEngine::DenseSolver portSolver; // the m x m Newton system

    //==========================================================================
    // Linearisation cache
    //
    // A sample's first Newton iteration starts from the port voltages the last
    // sample converged at, and a sample only converges at a point its limiters
    // left untouched -- `! limited` is half the exit test -- so the devices were
    // last linearised at exactly that vector, and the limiters, whose memory
    // already holds it, have nothing to do there. newtonOnPorts() keeps the
    // voltages it last linearised at, and when an iteration starts from the
    // same bits it reuses portCurrent and portJacobian instead of evaluating
    // every device again.
    //
    // Sound only while every device's linearise() is a pure function of its
    // port voltages and of what invalidatePortLinearisation() is called for:
    // a device's model (setDiodeModel(), setTransistorModel(), a rebuild), its
    // limiter memory (any limiter pass, clearState()) and a slow diode's stored
    // charge (updateReactiveState(), the bias solve). A MOSFET's is not -- it
    // warm-starts from its last evaluation -- so a circuit with one never
    // reuses (linearisationIsPure). A reuse replays exactly what evaluating
    // again would give, so the audio is the same to the bit; "Reusing the last
    // sample's linearisation changes nothing, to the bit" holds that.
    //==========================================================================
    std::vector<double> portLinearisedVoltage; // where portCurrent and portJacobian were evaluated
    bool portLinearisedFastMath = false;       // FastMath::isEnabled() when the cache was populated
    bool portLinearisationValid = false;
    bool linearisationIsPure = false; // no MOSFETs; fixed at buildPortList()
    bool reuseLinearisation = true;   // see setLinearisationCache()

    void invalidatePortLinearisation() noexcept { portLinearisationValid = false; }

    /** Scratch for the full-matrix Newton. It gets its own solver so that
        stamping devices into a copy of the system never disturbs `solver`, which
        holds the factorised linear matrix that DK and the linear fast path both
        depend on staying valid between samples. */
    CelineEngine::DenseSolver newtonSolver;

    bool reduceNewtonStep = true;
    std::vector<int> portBlockStart;            // the first port of each port's device
    std::vector<int> portBlockSize;             // ...and how many ports it has
    std::vector<int> activeRows;                // the current rows a reduced step keeps
    std::vector<double> activeSystem;           // I + D_a K_a, k x k
    std::vector<double> activeRhs;              // D_a r, then the solution
    std::vector<double> activeImpedanceScratch; // gathered K_a rows for one device block (maxPortsPerDevice * m)
    std::vector<double> portImpedanceColumnMax; // the largest |K| down each column
    int lastActiveRowCount = 0;

    // Cached LU factorisation of S = I + D_a K_a for Shamanskii polishing steps on
    // large reduced systems (k >= shamanskiiMinK), avoiding O(k^3) re-factorisation
    // while port voltages stay close to the point where S was factorised.
    static constexpr int shamanskiiMinK = 8;
    CelineEngine::DenseSolver activeSolver;
    std::vector<double> cachedActiveJacobian; // saved active rows of D for D_a r on reused steps
    int cachedActiveK = 0;
    bool cachedActiveValid = false;
    double cachedActiveDrift = 0.0; // cumulative max |dv| since activeSolver was factorised

    SolverStrategy requestedStrategy = SolverStrategy::Auto;
    SolverStrategy activeStrategy = SolverStrategy::DiscreteK;

    bool linearDirty = true;
    bool factorisationValid = false;
    bool operatingPointConverged = true;
    int lastIterationCount = 0;
    int nonConvergenceCount = 0;
    int heldInARow = 0; // samples held since the last one that converged; see heldRetryInterval
    int reversedCapacitorCount = 0;

    // Per-instance FastMath override: -1 = inherit global FastMath::isEnabled(), 0 = exact, 1 = fast.
    int fastMathMode = -1;

    // Cached DC operating point snapshot (sized in prepare(), populated by solveOperatingPoint())
    // so resetToOperatingPoint() can restore resting bias in O(N) on the audio thread.
    bool dcOperatingPointValid = false;
    std::vector<double> dcNodeVoltage;
    std::vector<double> dcPortVoltage;
    std::vector<double> dcCapVoltage;
    std::vector<double> dcInductorCurrent;
    std::vector<double> dcDiodeChargeCurrent;

    void captureOperatingPointSnapshot() noexcept;
    void restoreOperatingPointSnapshot() noexcept;
};
