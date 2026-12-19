# CLAUDE.md

Guidance for Claude Code working in this repository.

## What this is

**CelineEngine** is the circuit simulator behind Céline: modified
nodal analysis, SPICE-grade device models, and a DK-method solver fast enough to run a
drawn circuit as an audio plugin. It knows nothing about drawing, plugins or the UI —
it is a netlist in, samples out.

It is not built on its own. Like CelineUI, it is pulled into each plugin as a submodule
at `modules/CelineEngine` and compiled inside that plugin's `SharedCode`
(`CelineEngine.cmake`). Its includes are by repository: `#include <CelineEngine/Engine.h>`.

- **Edit a checkout beside the plugins** (`../CelineEngine`) and build a plugin against
  it with `-DCELINE_ENGINE_DIR=../CelineEngine`, never inside a plugin's
  `modules/CelineEngine`: a submodule checks out a commit, not a branch.
- **Commit and push the engine first, then move each plugin's submodule** to that
  commit. A pin to an unpushed commit breaks CI and every fresh clone.
- **The tests live in Céline**, which builds against this checkout: `tests/CelineEngine.cpp`,
  `tests/ComponentModels.cpp` and the benchmarks there. Some of them build drawn sheets,
  which only Céline can do. The datasheets every model is fitted to are in Céline's
  `docs/specs/<kind>/`.
- A change here changes the sound of every sheet in Céline. Run Céline's
  `[heavysheets]` tests before and after anything in the solver: six real amps,
  embedded in `tests/HeavyAmpSheets.cpp`, each held to settling every sample and
  to its output level (the same file's hidden `[.diagnostics]` cases time them).
  Céline's hidden `[.sheets]` bench renders real sheets against a reference and a
  tight-tolerance render; run it too where it is set up.

## Layout

The sources are all in `CelineEngine/`; `LIMITATIONS.md` is at the root.

- `Components/` - one header per component type, each holding its parameters and its device models. Nothing here knows how to stamp or solve.
  - `Types.h` - `NodeIndex` / `ComponentId` aliases
  - `Ports.h` - the port abstraction every nonlinear device presents to the solver
  - `Junction.h` - p-n junction maths shared by every semiconductor (gmin, exponential I-V, SPICE voltage limiting)
  - `SpaceCharge.h` - the valve equivalent: 3/2-power Child-Langmuir flow, stable softplus, step limiting
  - `Resistor.h`, `Capacitor.h`, `Inductor.h`, `Potentiometer.h/.cpp` - linear parts
  - `VoltageSource.h` - DC supplies, AC windings and LFOs (needs an MNA branch row, not a conductance). The varying part is a sine, triangle or square (`Waveform`) counted in **turns**, not radians: `turnsPerSample` is worked out from the frequency when the rate or the source is set (less whole turns, since a sampled wave above the rate is its alias), so a sample is one add and one compare-and-subtract, and `voltageAt()` is the only place a shape is written. **The bias point is solved where the wave starts** (`startTurn`), which `clearState()` puts it back to, so the first sample follows on from the operating point: a mains winding (`addAcVoltageSource`) starts at its peak, so its reservoir capacitor starts charged; an LFO (`addLfoSource`) at 0. A mains winding used to be solved at its peak and then start at zero, a step of its whole amplitude on the first sample.
  - `CurrentSource.h` - an ideal current source, `amps` through it from `from` to `to` (SPICE's `I from to`). No row and no conductance: a constant term on the right-hand side, ramped with the supplies in the bias solve.
  - `Diode.h`, `Transistor.h`, `Jfet.h`, `Mosfet.h` - semiconductors and their models. A `Diode` with `breakdownVoltage` set is a Zener; one with `transitTime` stores charge (integrated backward-Euler inside the device, zeroed for the bias solve); `seriesResistance` and a guard ring are wired by `addDiode()` on an internal node, as a BJT model flagged `darlington` is wired by `addTransistor()` as two devices. Every model added from the MOSFET on is fitted to a datasheet or taken from the vendor's card, and its header comment and `tests/ComponentModels.cpp` say which, and how close it lands. **The device equations are SPICE's**, checked in ngspice with identical parameters to 0.05 mV: the BJT's Early effect is Gummel-Poon's q1 = 1/(1 − Vbc/VAF), not the level-1 (1 + Vce/VAF) it once was (that read every vendor's VAF ~1% wrong), and the JFET has both gate junctions plus CGS/CGD. A vendor card is not automatically right — Fairchild's 2N3904 card gives 0.6× its own sheet's gain, onsemi's J201 card has a −3.95 V pinch-off — so models are fitted to the maker's *measured* curves (digitised from the PDF's vector paths) and the cards are what they are checked against. Every source used lives under Céline's `docs/specs/<kind>/` with a README saying what each file is for.
  - `Vccs.h` - voltage-controlled current source (linear); the primitive that makes amplifiers expressible
  - `IdealOpAmp.h` - a nullor: one constraint row, no ports, no saturation. Cheaper and exact where the op-amp's limits don't matter
  - `Transformer.h` - ideal N-winding transformer (one row per winding). Compose with an inductor across the primary for magnetising inductance, series L/R for leakage and losses — which is what the drawn transformer's **Real** model does for you, in `SchematicBuilder`, rather than here
  - `OpAmp.h` - op-amp parameters. **Not a device**: `addOpAmp()` assembles one from a resistor, two `Vccs`, a capacitor and two diodes (plus two `Vccs` for the input bias current), so the gain is linear and only the clamp diodes reach the Newton loop. See the header for why a single nonlinear device broke DK. A model with a `slewRate` swaps the input `Vccs` for a `DifferentialPair` (`DifferentialPair.h`): the Boyle macromodel's long-tailed pair, whose tail current over the compensation capacitor *is* the slew rate. It is a nonlinear element on the differential input — the shape that once broke DK — so its step limiter matters and a test holds DK and full Newton to one answer on a hard-driven LM308. It costs two Newton ports, so `SchematicBuilder` fits it only where `OpAmpModel::slewsAt()` says the part can slew at the circuit's running rate (a sample can ask at most swing × rate of it): on 9 V at 48 kHz only the LM308 qualifies. Checked against TI's own µA741 Boyle card in ngspice; the input common-mode range and output current limit are deliberately not modelled, for reasons in `LIMITATIONS.md`. Each model also carries a `phaseMargin`, which adds a second pole on a buffered RC node (linear: a node, no Newton port) and raises the dominant pole so the gain crosses unity at `gainBandwidth`. **`gainBandwidth` is the datasheet's unity-gain *crossing*, not a follower's closed-loop bandwidth** — reading the 741's rise time as the latter once left it 8–11% too loud at 10–20 kHz. Céline's `tests/CelineEngine.cpp` holds the TL072 and LM741 to TI's cards on a gain-101 stage, amplitude and phase. **The rail clamp's saturation current is scaled by the input transconductance** and its knee is a quarter of a junction's, so it conducts by the overdrive in volts, not by the gain node's arbitrary current scale. A plain 1N4148 there let the clip level drift 0.4 V with drive. Headroom is quoted at ±15 V into `headroomLoad` and moved per volt of supply by `headroomPerSupplyVolt` only where a sheet plots it (the TL072, the 741). The 741's two sides differ, so `negativeRailHeadroom` gives the negative side its own figure, and its open-loop gain follows the supply through `openLoopGainSupplyExponent` (use `openLoopGainOnRails()`, never the raw ±15 V field). Every new figure has to hold at both 9 V and ±15 V, which the clip-level test runs. **The drawn op-amp takes both rails**: *Supply +* and *Supply −*. The second is a rail (`ElementInfo::valueBIsRail`), so zero is an answer — ground, a single supply — rather than an unfilled value: it is neither drawn red nor refused, a sheet saved before the field reads it as zero, and whatever is typed is taken as that many volts below ground. A ±15 V preamp is drawn as its schematic draws it, references at ground; the old workaround, 30 V around a 15 V virtual ground, is the same circuit to within the 1.5 mV the bias solve's gmin puts between them, which "A drawn op-amp runs on a split supply" in `tests/ComponentModels.cpp` holds. `inputBiasCurrent` is signed by the input pair (into the pins for NPN, out for the 4558's PNP) and drawn by two `Vccs` reading the clamp rails, because a rail of its own cost 7% on the two-op-amp pedal. The 9 V clipping shape is held to TI's cards in Céline's `tests/CelineEngine.cpp` too.
  - `PowerAmp.h` - the LM386, assembled the same way by `addPowerAmp()`: the datasheet's internal resistor network literally, ideal followers holding the pair emitters, and a gain node rolled off by one capacitor. Its gain node sits at a high impedance on purpose — see `gainNodeResistance` — so an overdriven loop hands the clamps milliamps rather than amps.
  - `VacuumDiode.h`, `Triode.h`, `Pentode.h` - valves, Koren models. **Every model is fitted here to its maker's datasheet (JJ's, but for the EF86, which is G.E.C.'s) and reproduces Ia, gm and ra at the quoted operating point** — all four triodes, all nine pentodes, all three rectifiers. The pentodes add one term to Koren's: a plate slope, `Ip *= 1 + Vpk/VA` (`plateSlopeVoltage`), because Koren's single arctangent cannot set both the knee and the plate resistance. Seven of the nine carry it — operating point exact, knee and slope fitted to their sheets' plate families, digitised from the vector paths (the EF86's from a scan) — and `tests/ComponentModels.cpp` embeds those families. The 6V6S keeps Koren's form: its sheet has no pentode family to fit to. So does the EF806S, whose family Koren's form already meets. `plateSlopeVoltage` sits *after* `gridPerveance` in the struct on purpose — the models use aggregate initialisation in field order. Koren's own published sets were 20–30% out at that point on the triodes and had plate resistance 2–6× too high on the pentodes, so "it's Koren's set" is not evidence of anything; check before trusting. Each model's header comment records what it was fitted to and how well.

  Triodes carry two formulations, selected by `TriodeModel::formulation`. **Koren** fits published curves and is what the datasheet-derived models use. **Dempwolf-Zolzer** (DAFx-11) is fitted to *measurements* of three individual 12AX7s, and is the only path with a real grid current — Koren has none, so this project bolts a guessed perveance onto it, and that guess draws 60% too much at Vg = +1 V. D-Z costs about 2% more per sample. Both share the same ports, so neither needs solver support; `linearise()` branches once. What fitting a point still doesn't buy you is in **`LIMITATIONS.md`** under "Valves" — read it before trusting a valve result.
  - `FastMath.h` - approximations of `exp`, `log` and `pow`, and the process-wide switch that turns them on. Accurate to ~3e-10 relative, four orders tighter than the Newton tolerance they feed. Whether they are *faster* is a platform question: measured a wash on Apple Silicon, because Apple's libm is already excellent. `sqrt` is deliberately absent — it is one instruction.
  - `Finite.h` - `Finite::isFinite()` and `isNaN()`, the only finiteness tests to use on the audio path. Windows Release is built with fast math (`/fp:fast`; macOS and Linux are plain `-O3`), which folds `std::isfinite` to true and `std::isnan` to false, and clang folds a plain exponent-bits test too (it treats it as a class test on a float it has been told is never NaN); these hide the bits behind an empty `asm` first. Use them for any guard that must catch NaN or infinity in the shipped plugin.
  - `Components.h` - umbrella include
- `Solver.h` - dense LU with partial pivoting, allocation-free once sized. Stores the reciprocal of each pivot so back substitution multiplies rather than divides. **Both substitutions run a column at a time**, from a transposed copy of the factors made at the end of `factorise()`: written a row at a time, as dot products, every multiply-add waited on the one before it, and on a 19-port sheet that made the solve the costliest function in the engine. `factoriseAndSolve()` is for a matrix used once — a Newton Jacobian, in the DK port loop and in full Newton alike — and carries the right-hand side through the elimination instead. Its elimination is `DenseSolver::eliminateAndSolve()`, which the reduced Newton step calls too. Both keep the pivot reciprocals on the matrix's own diagonal (the reduced step because its size changes per call, `factoriseAndSolve()` because nothing reads them after the back substitution), which is what lets every Newton system of eight rows or fewer take the unrolled `eliminate<N>`: one routine, because a test holds the reduced step to the full step to the bit, and `factorise()` shares its pivot choice and singularity threshold. The DK Newton loop builds its residual and Jacobian a column at a time for the same reason. Measured with the hidden `[.sheets]` bench (`tests/SheetBench.cpp`, git-ignored, reads `../_test schematics`): 11–22% off three real sheets, output within −150 dB of before. Header-only, so the Newton systems' elimination inlines and unrolls for n ≤ 8 (one template, `eliminate<N>`, with N = 0 for any size). Since the per-sample right-hand side became a product of precomputed columns, `solveInPlace()` runs only when the system changes.
- `Engine.h` - `Circuit`, and the class comment explaining the DK method. Read this first.

  **The per-sample right-hand side is solved as a sum of precomputed columns.**
  `b` is `vIn` times the input coupling, plus each capacitor's and inductor's
  companion current times its ±1 stamp, plus each supply's voltage on its branch
  row and each current source's current on its two nodes, so `A⁻¹b` is the same weighted sum of `A⁻¹e_k`. Each `A⁻¹e_k` is computed
  at the `rebuildLinearSystem()` that factorises the matrix
  (`precomputeLinearTermColumns()`), and a sample is one dense product,
  `solveLinearTerms()`, instead of building `b` and two triangular substitutions.
  Only the linear and DK paths take it (`usesLinearTerms()`); full Newton, the
  operating point and the DC system build `b` with `buildRightHandSide()`. The
  terms are laid out in `buildRightHandSide()`'s order (input, capacitors,
  inductors, voltage sources, current sources) and stamped with the same `stampCurrentSource()`, and **the
  two must stay in step**: a new kind of right-hand-side term goes into
  `buildRightHandSide()`, `buildLinearTerms()`, `precomputeLinearTermColumns()`
  and `buildLinearCoefficients()` together. "The precomputed right-hand side
  matches the one full Newton builds" in Céline's `tests/CelineEngine.cpp` holds
  them to one answer.

  The product runs a column at a time, four columns a pass, each row adding its
  terms in term order. A dot product a row was a chain of dependent multiply-adds
  as long as the sheet has terms: free on a tone stack's eight, but a real amp
  has about as many terms as nodes, and there it was slower than the
  substitutions it replaced. The cost moves to the rebuild, one triangular solve
  per term: a knob move on a full amp rebuilds in about 160 µs instead of 57, on
  the audio thread, once per block while the knob moves. Measured on Apple
  Silicon in Release: 9–14% faster on the heavy amp sheets, 25% summed over the
  prefab circuits, 81% on a tone stack, output within −145 dB of before.
- `Engine.cpp` - netlist construction, component updates, node naming, prepare()/reset()
- `EngineSolve.cpp` - stamping, DK precomputation, the Newton loops, per-sample process()
- `Circuits.h/.cpp` - **the engine's test bench, not how the plugin builds circuits.** The plugin builds from the drawing, through `SchematicBuilder`; nothing in Céline's `source/` calls anything here. What keeps it is Céline's `tests/CelineEngine.cpp` and `benchmarks/`, which need circuits whose behaviour is known independently of this codebase — a one-pole whose corner is arithmetic, a tone stack with a published curve, an op-amp overdrive transcribed from a SPICE netlist. A drawn schematic can't play that role: it would only confirm that the builder and the engine agree with each other. Anything here with no caller is dead and should go.
- **`LIMITATIONS.md` - what the simulation does not model, ordered by audible impact. Read before trusting a result or blaming a circuit.**
- `Profiling.h` - per-phase counters on the per-sample path, one `CELINE_ENGINE_PROFILE_SCOPE(Slot);` line at the top of each phase's function, nothing at all unless `CELINE_ENGINE_PROFILE` is defined. Céline's `tests/HeavyAmpSheets.cpp` holds the hidden `[.diagnostics]` cases that print tables: `Engine diagnostics: phase breakdown` (needs the macro), `circuit cost`, `iteration counts` (read it before trying to cut iterations), `oversampling budget` (the share of a 48 kHz output sample each circuit takes at 1–16×, measured at the real rate) and `non-convergence rate`, each over the prefab circuits and the heavy amp sheets.

### Adding a nonlinear device

Nonlinear devices are described entirely by their **ports** (see `Components/Ports.h`) — node pairs whose voltage drives the device and through which its current flows. A device provides four free functions in `CircuitComponents`:

```cpp
constexpr int portCount(const MyDevice&);
void fillPorts(const MyDevice&, Port* out);
bool limitPortVoltages(MyDevice&, double* v);   // damp the Newton step
void linearise(const MyDevice&, const double* v, DeviceLinearisation& out);
```

Then add a `std::vector<MyDevice>` to `Circuit`, an `add*` function, a `get*Currents()` reading, and one line to `forEachNonlinearDevice()` in `EngineSolve.cpp`. That single function defines the port ordering for every pass that walks devices in step (`buildPortList`, `limitPortVoltages`, `linearisePorts`), so there is one place to edit rather than three that have to agree. `clearState()` in `Engine.cpp` still needs its own entry, since each device type resets different members. No stamping or solver code is needed — the solver only ever sees ports.

**Terminal currents are read off the device** (`Circuit::getTransistorCurrents()` and its siblings, `TerminalCurrents`): the model is evaluated, on a copy, at the node voltages the circuit holds (after `reset()`, the bias point) through the same `linearise()`, and each terminal's current follows from the ports, each port's current flowing in at its first node and out at its second. In the order the `add*` function takes the terminals, positive flowing in, the whole part (a Darlington's two halves, a diode's guard ring; a diode's stored charge left out, since none flows at DC). Céline's operating point reads them, so a transistor's Ic is known whatever its collector is wired to; Kirchhoff's law at a node, which it used before, knows a current only where it knows every other one there. Off the audio path. Op-amps and the power amp are assembled from parts and have none.

**`linearise()` must be a pure function** of the port voltages it is handed, the device's model, and constants derived from the model when the model is set — a `deriveConstants()` (the pentode's reciprocals, the differential pair's linear range) or a field the `add*`/`set*Model` call fills (a diode's `vCrit`). Never a cache filled lazily inside it: the linearisation cache replays a sample's last evaluation instead of repeating it, which is only the same thing if the evaluation reads nothing else. A device whose evaluation does read other state must call `invalidatePortLinearisation()` wherever that state moves, as the diode's stored charge does, or be excluded in `buildPortList()`, as the MOSFET is. A device built by hand in a test needs its `deriveConstants()` too.

### Stamping: one description, two systems

The cached per-sample system and the DC operating-point system are the same circuit seen two ways. `stampTopology()` in `EngineSolve.cpp` is written once for everything that stamps identically into both (resistors, `Vccs`, ideal op-amps, transformers, and a voltage source's ±1 pattern), and is templated on what to do with a terminal whose voltage is already known — the input node's coupling in one case, a fixed RHS contribution in the other. Only the genuinely physical differences stay in the callers: capacitors are open at DC, inductors are shorts, and a source's voltage lives in the per-sample RHS so an AC winding can vary without touching the cached matrix. Keep it that way; two copies that must agree exactly is how a bias point quietly stops describing the circuit that actually runs.

### Solver strategy

Two paths, chosen per circuit at `prepare()` time by `SolverStrategy::Auto`:

- **DK** eliminates the linear part once and runs Newton on the `m` ports. Wins when `m < n`, which is the case for anything valve-shaped (lots of linear plumbing, few nonlinear devices).
- **Full Newton** stamps devices into the whole `n × n` and re-factorises each iteration. Wins for small circuits where `m >= n`, e.g. a shunt diode clipper (1 unknown node, 2 ports).

Because DK lifts the nonlinear devices out of the linear matrix, **every port gets `gmin` stamped across it there as well**. Without that, a node whose only company is semiconductor terminals — a transistor's collector wired straight to the next one's base, an ordinary direct-coupled pair — has no conductance in the linear system at all and the factorisation is singular. That failure was silent: the DC system stamps the devices properly, so the bias point solved and looked right, while `process()` saw an invalid factorisation and returned 0 for every sample. This is what SPICE's gmin is for, and the device models already add the same 1e-12 inside their own port currents.

Components that state a *constraint* rather than a current — `VoltageSource`, `IdealOpAmp`, `Transformer` — take extra MNA rows after the node rows, allocated in `prepare()` via `idealOpAmpRowOffset` / `transformerRowOffset`. They are linear, so they cost nothing per sample beyond matrix size.

Force one with `setSolverStrategy()` to benchmark or to check the two agree — they match to ~1e-8 V.

**DK Newton converges on the residual as well as the step.** A small step is not enough on its own: the step is the residual over J = I + K di/dv, and behind an op-amp's input K di/dv reaches a million, so a step inside tolerance once left the port equations out by 6 V. The node voltages written back (z = zLinear − W i) then sat volts from the ports Newton had solved, the capacitors integrated voltages no device saw, and a diode's stored charge read from those nodes blew up the next sample (GitHub issue 5). `newtonOnPorts()` now also requires every port's residual inside the same tolerance; it costs one more O(m²) residual per sample, 1–5% measured. **A sample that does not converge is held**, never written back: ports and limiters return to where the sample began, nodes and reactive state stay as the last good sample left them (AC sources still advance), and the output repeats it. It is still counted in `getNonConvergenceCount()`. Holding cannot get a circuit past a fold — an op-amp astable or Schmitt trigger stays on its rail — but it never puts 1e38 V into the output or the capacitors. **A run of held samples skips continuation**, except every `heldRetryInterval`-th (32): spending the whole continuation budget on each sample of a fold cost about 990 iterations a sample, 3.9 s per second of audio on one op-amp astable in Release, which a host plays as break-up. Now it is about 55 (0.3 s). A failure straight after a sample that converged always gets the full attempt, so a sheet that never holds renders exactly as it did. "Newton stops on the circuit's equations, not on a small step" and "A sample that does not converge is held, not written back" in Céline's `tests/CelineEngine.cpp` hold both.

**A DK Newton step solves J step = residual, J = I + K di/dv**, and on a full amp that solve is most of what a sample costs: on a four-stage VH4 (28 ports) the Jacobian's assembly and factorisation were 70% of the time. di/dv is block diagonal, one row per device current, and a current that barely moves with its voltages — a valve grid that is not conducting — adds next to nothing to J. So each step keeps only the k rows that do and solves by Woodbury, J⁻¹ = I − K_a (I_k + D_a K_a)⁻¹ D_a, a k × k factorisation instead of the m × m one (`solveReducedNewtonStep()`). A row goes only when nothing it adds to J reaches 1e-6 of the unit diagonal, so every step is still Newton's: within −143 dB of the full step, the same iteration count to the sample, 29–35% less CPU on every valve amp and preamp measured. Past 85% of the rows it takes the full step, which is where transistor circuits always are (±2%, the row test). The residual — the circuit's own equations — is untouched, so this changes the route to the root, never the root. `setReducedNewtonStep(false)` exists for the test that holds it to the full step, not as an option.

**A sample's first Newton iteration reuses the device evaluation the last sample ended on** (the linearisation cache, `newtonOnPorts()`). It starts from the port voltages the last sample converged at, and a sample only converges where its limiters left every voltage alone, so the devices were last linearised at exactly that vector and the limiters' memory already holds it: limiting and linearising again there replays a known answer, a valve's four transcendentals each. The key is the voltage vector, compared bit for bit (`memcmp`, so −0.0 and 0.0 are different keys). It is sound only while `linearise()` is a pure function of its port voltages and what `invalidatePortLinearisation()` is called for — a model (`setDiodeModel()`, `setTransistorModel()`, any rebuild), limiter memory (every limiter pass, `clearState()`), a slow diode's stored charge (`updateReactiveState()`, the bias solve) — so a circuit with a MOSFET, whose evaluation warm-starts from its last one, never reuses (`linearisationIsPure`). Céline's "Reusing the last sample's linearisation changes nothing, to the bit" runs every prefab circuit and heavy amp with it on and off and holds the two to the bit and to the iteration count; `setLinearisationCache(false)` exists for that test. Measured on Windows (MSVC, Release) together with the rest of that change — every Newton solve on the unrolled `eliminate<N>`, one `exp()` a diode, the hot loops reading their vectors through hoisted pointers: 16–18% less CPU summed over the prefab circuits and heavy amps (three sets of interleaved runs), 4–26% on every circuit with a Newton loop and 15–17% on the four full amps, the same iteration count everywhere; a MOSFET stage, which never reuses, within 2% of where it was. A circuit that cannot reuse keeps no key either, so its loop is the one it ran before. Output identical to the bit in Debug, and in Release within −148 dB of before at the peak (−187 dB RMS).

What was measured and **not** kept, so it is not tried again on a hunch:

- **Reusing the Jacobian** across steps and samples (the chord method), and **Broyden's rank-one updates** to a kept one. Linear or superlinear convergence stopping on an error *estimate*: slower than the reduced step on every valve sheet but one, and −42 to −80 dB of error where the full step gives −126 dB.
- **A looser Newton tolerance.** 3–9% faster for −56 to −110 dB of error: the VH4 needs 4.4–4.8 iterations a sample whatever it is set to.
- **Seeding Newton from a straight-line extrapolation** of the last two samples. Exact, but it swings both ways by circuit (−9% on a fuzz, +5% on a synth-like pedal, +3% on the VH4) and nobody can tell in advance which way their sheet goes. Removed.
- **The amp's stage structure** — factorising each stage's block on its own. In the VH4's reduced system the couplings from a later stage back to an earlier one run from 0.2 to 33 times the diagonal (a gain stage DC-coupled to its follower, Miller capacitance tying grid to plate, the global feedback reaching the phase inverter), so there is no block-triangular structure to take exactly.

With the reduced step the VH4's time is still mostly the Newton loop's own linear algebra — the k × k solve, its assembly and the residual, 58% — then the valve equations (24%) and the per-sample linear solve (9%).

## Code quality

Warnings are errors, in Céline and wherever else this is built. Uses `.clang-format`-style
Allman braces, 4-space indentation, no column limit — match the surrounding code.

Everything on the per-sample path is realtime code: nothing allocates after
`prepare()`, nothing locks, nothing grows a container.

**"To the bit" holds within one build, not across them.** Céline compiles Release with
`-O3` and link-time optimisation on macOS and Linux, plus `/fp:fast` on Windows, from
Céline's `CMakeLists.txt` and JUCE's recommended flags. Inside one
binary the engine is deterministic, so a test may hold two routes through the same code
to the bit, and the cache test does. Across builds it may not: the optimiser (and on
Windows fast math) may round differently whenever code is reshaped, and an inline function from a
header is compiled into several objects and the linker keeps any one of them, so
recompiling six *test* files once changed one prefab circuit's output in its last bits
with no engine source touched. So "the same arithmetic, so the same answer" is checked in
Debug, which rounds as written: Céline's hidden `Engine diagnostics: render hash` prints
a fingerprint of every prefab circuit's and heavy amp's output at 48 and 192 kHz, and two
engines' Debug builds should print the same lines. Release builds are compared by how
far apart they are, not whether: set `RENDERHASH_DUMP` to a folder and the same case
writes every output there as raw floats.
