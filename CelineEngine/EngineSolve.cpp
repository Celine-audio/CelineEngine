//==============================================================================
/*
    The solving half of Circuit. Netlist construction, component updates and
    lifetime live in Engine.cpp; everything here is about turning that netlist
    into numbers, once per sample.

    Read Engine.h's class comment first -- it explains the DK method these
    functions implement. In short: the linear part of the circuit is eliminated
    ahead of time so that Newton iterates on the handful of nonlinear ports
    rather than on every node.
*/
//==============================================================================

#include "Engine.h"
#include "Profiling.h"
#include "Components/Finite.h"

#include <algorithm>
#include <cmath>
#include <cstring>

namespace
{
    /** Conductance an inductor is given when solving the DC operating point,
        where it should ideally be a dead short. Small enough to be a short next
        to anything else in an audio circuit, large enough not to wreck the
        matrix conditioning. */
    constexpr double dcInductorConductance = 1.0e3; // 1 milliohm
} // namespace

//==============================================================================
// Stamping
//
// Two systems -- the cached per-sample one and the DC one the operating point
// uses -- are the same circuit seen two ways. Only three things differ, each
// for a physical reason:
//
//     capacitors    a conductance per timestep here, an open circuit at DC
//     inductors     a conductance per timestep here, a short at DC
//     sources       the voltage lands in the per-sample right-hand side, so an
//                   AC winding can vary without touching the cached matrix
//
// Everything else is written once below and used by both, parameterised on the
// one remaining difference: what becomes of a terminal whose voltage is already
// known -- the input node's coupling in one case, a fixed right-hand side
// contribution in the other.
//
// Sharing it is not tidiness. Two copies that must agree exactly is how a bias
// point quietly stops describing the circuit that actually runs, which produces
// a plausible wrong answer rather than an obvious one.
//==============================================================================

template <typename KnownNodeTerm>
void Circuit::stampConductance(double* matrix, NodeIndex a, NodeIndex b, double g, KnownNodeTerm knownNodeTerm) noexcept
{
    const int ra = rowOf(a);
    const int rb = rowOf(b);

    if (ra >= 0)
        matrix[ra * systemSize + ra] += g;
    if (rb >= 0)
        matrix[rb * systemSize + rb] += g;

    if (ra >= 0 && rb >= 0)
    {
        matrix[ra * systemSize + rb] -= g;
        matrix[rb * systemSize + ra] -= g;
    }
    else if (ra >= 0)
    {
        // b is a known voltage, so its contribution is a constant current source.
        knownNodeTerm(ra, b, g);
    }
    else if (rb >= 0)
    {
        knownNodeTerm(rb, a, g);
    }
}

template <typename KnownNodeTerm>
void Circuit::stampTopology(double* matrix, KnownNodeTerm knownNodeTerm) noexcept
{
    for (const auto& r : resistors)
        stampConductance(matrix, r.a, r.b, 1.0 / r.ohms, knownNodeTerm);

    // Controlled sources: the current appears in one pair of rows and the
    // voltage driving it in a different pair of columns. That off-diagonal
    // placement is what makes an amplifier an amplifier, and it is linear.
    for (const auto& g : transconductances)
    {
        const int rFrom = rowOf(g.from);
        const int rTo = rowOf(g.to);

        for (int sign = 0; sign < 2; ++sign)
        {
            const NodeIndex control = sign == 0 ? g.controlPositive : g.controlNegative;
            const double gm = sign == 0 ? g.transconductance : -g.transconductance;
            const int rControl = rowOf(control);

            if (rControl >= 0)
            {
                if (rFrom >= 0)
                    matrix[rFrom * systemSize + rControl] += gm;
                if (rTo >= 0)
                    matrix[rTo * systemSize + rControl] -= gm;
            }
            else
            {
                // The controlling node's voltage is known, so its contribution
                // is a fixed current rather than a matrix entry.
                if (rFrom >= 0)
                    knownNodeTerm(rFrom, control, -gm);
                if (rTo >= 0)
                    knownNodeTerm(rTo, control, gm);
            }
        }
    }

    // Ideal op-amps: the output current is the unknown and the row holds the
    // inputs equal. Asymmetric against a voltage source -- the constraint is on
    // one pair of nodes, the current at a different one.
    for (size_t a = 0; a < idealOpAmps.size(); ++a)
    {
        const auto& amp = idealOpAmps[a];
        const int ampRow = idealOpAmpRowOffset + static_cast<int>(a);
        const int rOut = rowOf(amp.output);

        // The op-amp sources this current into the output node.
        if (rOut >= 0)
            matrix[rOut * systemSize + ampRow] -= 1.0;

        const int rPlus = rowOf(amp.inPlus);
        const int rMinus = rowOf(amp.inMinus);

        if (rPlus >= 0)
            matrix[ampRow * systemSize + rPlus] += 1.0;
        else
            knownNodeTerm(ampRow, amp.inPlus, -1.0);

        if (rMinus >= 0)
            matrix[ampRow * systemSize + rMinus] -= 1.0;
        else
            knownNodeTerm(ampRow, amp.inMinus, 1.0);
    }

    // Transformers. One unknown current per winding, and the same number of
    // equations: every winding shares the volts per turn, and the magnetomotive
    // forces sum to zero.
    int windingRow = transformerRowOffset;

    for (const auto& t : transformers)
    {
        const int firstRow = windingRow;

        for (int w = 0; w < t.windingCount; ++w)
        {
            const int ra = rowOf(t.windings[w].a);
            const int rb = rowOf(t.windings[w].b);

            if (ra >= 0)
                matrix[ra * systemSize + firstRow + w] += 1.0;
            if (rb >= 0)
                matrix[rb * systemSize + firstRow + w] -= 1.0;
        }

        // V(0)/N(0) = V(k)/N(k), written as N(k)*V(0) - N(0)*V(k) = 0 so there's
        // nothing to divide by.
        const auto& first = t.windings[0];

        for (int w = 1; w < t.windingCount; ++w)
        {
            const auto& other = t.windings[w];
            const int equation = firstRow + w - 1;

            auto term = [&](NodeIndex node, double coefficient)
            {
                const int r = rowOf(node);
                if (r >= 0)
                    matrix[equation * systemSize + r] += coefficient;
                else
                    knownNodeTerm(equation, node, -coefficient);
            };

            term(first.a, other.turns);
            term(first.b, -other.turns);
            term(other.a, -first.turns);
            term(other.b, first.turns);
        }

        // Sum of N(k)*I(k) = 0 -- an ideal core takes no magnetising current.
        const int ampereRow = firstRow + t.windingCount - 1;
        for (int w = 0; w < t.windingCount; ++w)
            matrix[ampereRow * systemSize + firstRow + w] += t.windings[w].turns;

        windingRow += t.windingCount;
    }

    // Voltage sources: the +/-1 pattern only. The voltage itself is the caller's
    // business -- see the note at the top of this section.
    for (size_t s = 0; s < voltageSources.size(); ++s)
    {
        const auto& source = voltageSources[s];
        const int sourceRow = numNodeUnknowns + static_cast<int>(s);
        const int rp = rowOf(source.positive);
        const int rn = rowOf(source.negative);

        // The branch current appears in the two node equations...
        if (rp >= 0)
            matrix[rp * systemSize + sourceRow] += 1.0;
        if (rn >= 0)
            matrix[rn * systemSize + sourceRow] -= 1.0;

        // ...and the source's own row states V(positive) - V(negative) = volts.
        if (rp >= 0)
            matrix[sourceRow * systemSize + rp] += 1.0;
        else
            knownNodeTerm(sourceRow, source.positive, -1.0);

        if (rn >= 0)
            matrix[sourceRow * systemSize + rn] -= 1.0;
        else
            knownNodeTerm(sourceRow, source.negative, 1.0);
    }
}

void Circuit::stampCurrentSource(double* rhsVector, NodeIndex a, NodeIndex b, double ieq) noexcept
{
    const int ra = rowOf(a);
    const int rb = rowOf(b);

    if (ra >= 0)
        rhsVector[ra] += ieq;
    if (rb >= 0)
        rhsVector[rb] -= ieq;
}

void Circuit::rebuildLinearSystem()
{
    std::fill(linearMatrix.begin(), linearMatrix.end(), 0.0);
    std::fill(inputCoupling.begin(), inputCoupling.end(), 0.0);

    double* matrix = linearMatrix.data();

    // Ground is 0 V so it contributes nothing at all; the input node changes
    // every sample, so its coefficient is kept here and read by whichever states
    // the right-hand side: buildRightHandSide() for full Newton, or
    // precomputeLinearTermColumns() for the linear and DK paths.
    auto toInputCoupling = [this](int row, NodeIndex node, double coefficient)
    {
        if (node == inputIndex)
            inputCoupling[static_cast<size_t>(row)] += coefficient;
    };

    for (auto& c : capacitors)
    {
        // A capacitor in series with its ESR: over one trapezoidal step the
        // capacitance looks like dt/2C ohms, so the branch is just those two
        // resistances in series. With no ESR this is the usual 2C/dt.
        c.halfStepResistance = dt / (2.0 * c.farads);
        c.conductance = 1.0 / (c.esrOhms + c.halfStepResistance);
        stampConductance(matrix, c.a, c.b, c.conductance, toInputCoupling);
    }

    for (auto& l : inductors)
    {
        l.conductance = dt / (2.0 * l.henries);
        stampConductance(matrix, l.a, l.b, l.conductance, toInputCoupling);
    }

    stampTopology(matrix, toInputCoupling);

    // gmin across every nonlinear port.
    //
    // DK lifts the nonlinear devices out of this matrix, so a node whose only
    // company is semiconductor terminals has no conductance in the linear system
    // at all and the factorisation is singular. Not an exotic case: a
    // transistor's collector wired to the next one's base is an ordinary
    // direct-coupled pair.
    //
    // The failure was invisible, which is the worse part -- the DC system stamps
    // the devices properly, so the operating point solved and looked right while
    // process() returned silence. This is what SPICE's gmin is for.
    for (const auto& port : ports)
        stampConductance(matrix, port.a, port.b, CircuitComponents::gmin, toInputCoupling);

    // Which rows vIn actually reaches -- typically one or two out of however
    // many the circuit has. Walking those rather than the whole vector is what
    // lets buildRightHandSide() start from a straight fill.
    inputCouplingRows.clear();

    for (int row = 0; row < systemSize; ++row)
        if (inputCoupling[static_cast<size_t>(row)] != 0.0)
            inputCouplingRows.push_back({row, inputCoupling[static_cast<size_t>(row)]});

    // The matrix is now final until the next value change. Factorise it once
    // here and every sample until then is just substitutions -- and, if there
    // are nonlinear devices, so is the DK precomputation that follows.
    factorisationValid = false;

    if (systemSize > 0)
    {
        std::copy(linearMatrix.begin(), linearMatrix.end(), solver.data());
        // Not asserted on. A singular netlist is a drawing somebody made, not a
        // programming error: SchematicBuilder checks hasUsableFactorisation()
        // and names the problem in the console. The assertion that used to be
        // here fired during the test suite's own failure-path cases, which is
        // an assertion that has stopped meaning anything.
        factorisationValid = solver.factorise();

        if (factorisationValid)
        {
            if (portCount > 0)
                precomputeDkSystem();

            // And the other half of the precomputation: what each term of the
            // right-hand side solves to, so a sample is one dense product.
            if (usesLinearTerms())
                precomputeLinearTermColumns();
        }
    }

    linearDirty = false;

    // Every netlist setter comes through here, and any of them may have changed
    // a device model out from under a cached linearisation.
    invalidatePortLinearisation();
    cachedActiveValid = false;
}

double Circuit::sourceVoltage(const VoltageSource& source) const noexcept
{
    return source.voltageAt(source.turn);
}

void Circuit::buildDcSystem(double sourceScale) noexcept
{
    std::fill(dcMatrix.begin(), dcMatrix.end(), 0.0);
    std::fill(dcRhs.begin(), dcRhs.end(), 0.0);

    double* matrix = dcMatrix.data();
    double* rhsVector = dcRhs.data();

    // A known terminal is a fixed voltage, so it becomes a fixed current on the
    // right-hand side. Both known nodes sit at 0 V in practice, so these terms
    // vanish -- written out anyway, since the DC solve has no business assuming
    // it.
    auto toDcRhs = [this, rhsVector](int row, NodeIndex node, double coefficient)
    {
        rhsVector[row] += coefficient * nodeVoltage[static_cast<size_t>(node)];
    };

    // Capacitors are open circuits at DC, so they aren't stamped at all.
    // Inductors are shorts.
    for (const auto& l : inductors)
        stampConductance(matrix, l.a, l.b, dcInductorConductance, toDcRhs);

    stampTopology(matrix, toDcRhs);

    // Each source's row states V(positive) - V(negative) = volts, ramped by
    // sourceScale so the operating point can bring the supplies up gradually.
    // A varying source is taken where its wave starts, because that is the
    // circuit at its first sample: see VoltageSource::startTurn.
    for (size_t s = 0; s < voltageSources.size(); ++s)
    {
        const auto& source = voltageSources[s];
        rhsVector[static_cast<size_t>(numNodeUnknowns) + s] +=
            source.voltageAt(source.startTurn) * sourceScale;
    }

    // Current sources ramp with the supplies.
    for (const auto& source : currentSources)
        stampCurrentSource(rhsVector, source.to, source.from, source.amps * sourceScale);

    // Without this, any node reachable only through capacitors would have an
    // all-zero row.
    for (int row = 0; row < numNodeUnknowns; ++row)
        matrix[row * systemSize + row] += CircuitComponents::gmin;
}

//==============================================================================
// Nonlinear ports
//==============================================================================

template <typename Fn>
void Circuit::forEachNonlinearDevice(Fn fn)
{
    // The one place the order of the nonlinear devices is decided, and with it
    // the layout of the port list. Three passes below -- build, limit,
    // linearise -- walk devices in step and line up only because they all come
    // through here. Hand-written, that agreement is an invariant maintained in
    // three places.
    //
    // The running port offset is handed to the callback rather than tracked by
    // it, so the whole thing inlines to what the hand-written loops did.
    int firstPort = 0;

    auto visit = [&fn, &firstPort](auto& device)
    {
        fn(device, firstPort);
        firstPort += CircuitComponents::portCount(device);
    };

    for (auto& d : diodes)
        visit(d);

    for (auto& t : transistors)
        visit(t);

    for (auto& d : vacuumDiodes)
        visit(d);

    for (auto& t : triodes)
        visit(t);

    for (auto& p : pentodes)
        visit(p);

    for (auto& j : jfets)
        visit(j);

    for (auto& m : mosfets)
        visit(m);

    for (auto& d : differentialPairs)
        visit(d);
}

void Circuit::buildPortList()
{
    ports.clear();
    deviceBlocks.clear();

    CircuitComponents::Port scratch[CircuitComponents::maxPortsPerDevice];

    forEachNonlinearDevice(
        [&](const auto& device, int firstPort)
        {
            juce::ignoreUnused(firstPort); // ports.size() is the same thing here
            const int n = CircuitComponents::portCount(device);
            CircuitComponents::fillPorts(device, scratch);
            deviceBlocks.emplace_back(static_cast<int>(ports.size()), n);
            ports.insert(ports.end(), scratch, scratch + n);
        });

    portCount = static_cast<int>(ports.size());

    const auto m = static_cast<size_t>(portCount);
    portRowA.assign(m, -1);
    portRowB.assign(m, -1);
    portInputCoupling.assign(m, 0.0);
    portVoltage.assign(m, 0.0);
    portVoltageStart.assign(m, 0.0);
    portOpenTarget.assign(m, 0.0);
    portOpenStart.assign(m, 0.0);
    portVoltageReached.assign(m, 0.0);
    portCurrent.assign(m, 0.0);
    portOpenVoltage.assign(m, 0.0);
    portResidual.assign(m, 0.0);
    portJacobian.assign(m * m, 0.0);
    portImpedance.assign(m * m, 0.0);
    portImpedanceByColumn.assign(m * m, 0.0);
    portJacobianColumn.assign(m, 0.0);
    portTransfer.assign(static_cast<size_t>(systemSize) * m, 0.0);
    portSolver.resize(portCount);

    portBlockStart.assign(m, 0);
    portBlockSize.assign(m, 0);

    for (const auto& [firstPort, blockSize] : deviceBlocks)
        for (int p = firstPort; p < firstPort + blockSize; ++p)
        {
            portBlockStart[static_cast<size_t>(p)] = firstPort;
            portBlockSize[static_cast<size_t>(p)] = blockSize;
        }

    activeRows.assign(m, 0);
    activeSystem.assign(m * m, 0.0);
    activeRhs.assign(m, 0.0);
    activeImpedanceScratch.assign(static_cast<size_t>(CircuitComponents::maxPortsPerDevice) * m, 0.0);
    portImpedanceColumnMax.assign(m, 0.0);

    activeSolver.resize(portCount);
    cachedActiveJacobian.assign(static_cast<size_t>(CircuitComponents::maxPortsPerDevice) * m, 0.0);
    cachedActiveK = 0;
    cachedActiveValid = false;
    cachedActiveDrift = 0.0;

    portLinearisedVoltage.assign(m, 0.0);
    invalidatePortLinearisation();
    linearisationIsPure = mosfets.empty();

    for (int p = 0; p < portCount; ++p)
    {
        const auto& port = ports[static_cast<size_t>(p)];
        portRowA[static_cast<size_t>(p)] = rowOf(port.a);
        portRowB[static_cast<size_t>(p)] = rowOf(port.b);

        // A port terminal sitting on the input node picks up vIn directly rather
        // than through the matrix, since that node isn't an unknown.
        double coupling = 0.0;
        if (port.a == inputIndex)
            coupling += 1.0;
        if (port.b == inputIndex)
            coupling -= 1.0;
        portInputCoupling[static_cast<size_t>(p)] = coupling;
    }
}

bool Circuit::limitPortVoltages() noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(Limiters);

    // The limiter writes every device's memory, so a linearisation cached
    // against an earlier pass can no longer be trusted to be the one this point
    // would produce. Only newtonOnPorts() re-marks it valid.
    invalidatePortLinearisation();

    bool limited = false;

    double* const voltage = portVoltage.data();

    forEachNonlinearDevice(
        [&limited, voltage](auto& device, int firstPort)
        {
            limited |= CircuitComponents::limitPortVoltages(device, voltage + firstPort);
        });

    return limited;
}

void Circuit::settleLimiters(const std::vector<double>& target) noexcept
{
    // Each device's limiter damps a step against the voltage it last
    // linearised around, which it remembers. Restarting Newton from a known
    // point needs that memory moved there first: otherwise the first iteration
    // clamps the start towards wherever the abandoned attempt was -- up to ten
    // volts on a grid, a hundred on a plate -- and the restart begins from a
    // point that solves nothing. Measured: continuation failing its very first
    // sub-step, a thousandth of a sample from an exact solution.
    //
    // Limiting towards the target until no device acts moves every memory
    // there by each device's own rules, polarity and reflections included,
    // with nothing device-specific here. A limiter that does not act has
    // recorded exactly the voltage it was given -- which every limiter must
    // reach for Newton to converge at all, so this ends.
    for (int pass = 0; pass < maxLimiterSettlingPasses; ++pass)
    {
        std::copy(target.begin(), target.end(), portVoltage.begin());

        if (! limitPortVoltages())
            break;
    }

    std::copy(target.begin(), target.end(), portVoltage.begin());
}

void Circuit::linearisePorts() noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(Linearise);

    invalidatePortLinearisation();

    // portJacobian is deliberately not zeroed: every device overwrites its own
    // diagonal block and nothing reads outside one, since stampPorts() and the
    // K*di/dv product both walk deviceBlocks.
    CircuitComponents::DeviceLinearisation linearised{};

    const int m = portCount;
    double* const current = portCurrent.data();
    double* const jacobian = portJacobian.data();
    const double* const voltage = portVoltage.data();

    // Each device fills a square block on the diagonal: its ports interact with
    // each other and with nothing else. The block-diagonal structure is what
    // keeps this cheap however many devices there are.
    forEachNonlinearDevice(
        [&linearised, m, current, jacobian, voltage](const auto& device, int firstPort)
        {
            const int n = CircuitComponents::portCount(device);
            CircuitComponents::linearise(device, voltage + firstPort, linearised);

            for (int r = 0; r < n; ++r)
            {
                current[firstPort + r] = linearised.current[r];
                double* const row = jacobian + static_cast<size_t>(firstPort + r) * static_cast<size_t>(m) + firstPort;

                for (int c = 0; c < n; ++c)
                    row[c] = linearised.jacobian[r * n + c];
            }
        });
}

void Circuit::readPortVoltagesFromNodes() noexcept
{
    invalidatePortLinearisation();
    cachedActiveValid = false;

    for (int p = 0; p < portCount; ++p)
    {
        const auto& port = ports[static_cast<size_t>(p)];
        portVoltage[static_cast<size_t>(p)] =
            nodeVoltage[static_cast<size_t>(port.a)] - nodeVoltage[static_cast<size_t>(port.b)];
    }
}

void Circuit::stampPorts(double* matrix, double* rhsVector) noexcept
{
    // Port p carries current i_p from its node a to its node b. Linearised,
    //     i_p = sum_q J[p][q] * v_q + ieq_p
    // and each v_q is itself a node-voltage difference, so one Jacobian entry
    // lands in up to four places in the matrix.
    for (const auto& [firstPort, blockSize] : deviceBlocks)
    for (int p = firstPort; p < firstPort + blockSize; ++p)
    {
        const int ra = portRowA[static_cast<size_t>(p)];
        const int rb = portRowB[static_cast<size_t>(p)];

        double equivalentCurrent = portCurrent[static_cast<size_t>(p)];

        // Only this device's own ports can appear in row p; the rest of the row
        // is structurally zero.
        for (int q = firstPort; q < firstPort + blockSize; ++q)
        {
            const double j = portJacobian[static_cast<size_t>(p * portCount + q)];

            const auto& portQ = ports[static_cast<size_t>(q)];
            const int ca = portRowA[static_cast<size_t>(q)];
            const int cb = portRowB[static_cast<size_t>(q)];

            // Move the tangent's constant term to the right-hand side. Written
            // against the limited port voltage, which is where the tangent was
            // actually taken, not against whatever the nodes currently say.
            equivalentCurrent -= j * portVoltage[static_cast<size_t>(q)];

            if (ra >= 0)
            {
                if (ca >= 0)
                    matrix[ra * systemSize + ca] += j;
                else
                    rhsVector[ra] -= j * nodeVoltage[static_cast<size_t>(portQ.a)];

                if (cb >= 0)
                    matrix[ra * systemSize + cb] -= j;
                else
                    rhsVector[ra] += j * nodeVoltage[static_cast<size_t>(portQ.b)];
            }

            if (rb >= 0)
            {
                if (ca >= 0)
                    matrix[rb * systemSize + ca] -= j;
                else
                    rhsVector[rb] += j * nodeVoltage[static_cast<size_t>(portQ.a)];

                if (cb >= 0)
                    matrix[rb * systemSize + cb] += j;
                else
                    rhsVector[rb] -= j * nodeVoltage[static_cast<size_t>(portQ.b)];
            }
        }

        if (ra >= 0)
            rhsVector[ra] -= equivalentCurrent;
        if (rb >= 0)
            rhsVector[rb] += equivalentCurrent;
    }
}

//==============================================================================
// DK precomputation
//==============================================================================

void Circuit::precomputeDkSystem()
{
    // W = A^-1 N'. One triangular solve per port against the already-factorised
    // linear matrix, so O(n^2) each -- the expensive part, done once per value
    // change rather than once per sample.
    for (int p = 0; p < portCount; ++p)
    {
        double* column = portTransfer.data() + static_cast<size_t>(p) * static_cast<size_t>(systemSize);
        std::fill(column, column + systemSize, 0.0);

        const int ra = portRowA[static_cast<size_t>(p)];
        const int rb = portRowB[static_cast<size_t>(p)];

        if (ra >= 0)
            column[ra] += 1.0;
        if (rb >= 0)
            column[rb] -= 1.0;

        solver.solveInPlace(column);
    }

    // K = N W: the impedance the circuit presents between each pair of ports.
    for (int p = 0; p < portCount; ++p)
    {
        const int ra = portRowA[static_cast<size_t>(p)];
        const int rb = portRowB[static_cast<size_t>(p)];

        for (int q = 0; q < portCount; ++q)
        {
            const double* column = portTransfer.data() + static_cast<size_t>(q) * static_cast<size_t>(systemSize);
            double k = 0.0;

            if (ra >= 0)
                k += column[ra];
            if (rb >= 0)
                k -= column[rb];

            portImpedance[static_cast<size_t>(p * portCount + q)] = k;
            portImpedanceByColumn[static_cast<size_t>(q * portCount + p)] = k;
        }
    }

    for (int q = 0; q < portCount; ++q)
    {
        const double* column = portImpedanceByColumn.data() + static_cast<size_t>(q * portCount);
        double largest = 0.0;

        for (int p = 0; p < portCount; ++p)
            largest = std::max(largest, std::abs(column[p]));

        portImpedanceColumnMax[static_cast<size_t>(q)] = largest;
    }
}

//==============================================================================
// Solving
//==============================================================================

void Circuit::buildLinearTerms()
{
    if (! usesLinearTerms())
    {
        linearTermCount = 0;
        linearTermCoefficient.clear();
        linearTermColumns.clear();
        return;
    }

    linearTermCount = (inputIndex >= 0 ? 1 : 0)
                    + static_cast<int>(capacitors.size())
                    + static_cast<int>(inductors.size())
                    + static_cast<int>(voltageSources.size())
                    + static_cast<int>(currentSources.size());

    linearTermCoefficient.assign(static_cast<size_t>(linearTermCount), 0.0);
    linearTermColumns.assign(static_cast<size_t>(systemSize) * static_cast<size_t>(linearTermCount), 0.0);
}

void Circuit::precomputeLinearTermColumns()
{
    if (linearTermCount == 0 || systemSize == 0 || ! factorisationValid)
        return;

    const auto n = static_cast<size_t>(systemSize);
    double* column = linearTermColumns.data();

    // Each term's stamp is written into its own column exactly as
    // buildRightHandSide() adds it to b, with a coefficient of one, and solved
    // there in place.
    auto beginColumn = [&column, n]
    {
        std::fill(column, column + n, 0.0);
        return column;
    };

    auto finishColumn = [this, &column, n]
    {
        solver.solveInPlace(column);
        column += n;
    };

    if (inputIndex >= 0)
    {
        double* stamp = beginColumn();
        for (const auto& [row, coefficient] : inputCouplingRows)
            stamp[row] += coefficient;
        finishColumn();
    }

    for (const auto& c : capacitors)
    {
        stampCurrentSource(beginColumn(), c.a, c.b, 1.0);
        finishColumn();
    }

    for (const auto& l : inductors)
    {
        stampCurrentSource(beginColumn(), l.a, l.b, 1.0);
        finishColumn();
    }

    for (size_t s = 0; s < voltageSources.size(); ++s)
    {
        beginColumn()[static_cast<size_t>(numNodeUnknowns) + s] = 1.0;
        finishColumn();
    }

    for (const auto& source : currentSources)
    {
        stampCurrentSource(beginColumn(), source.to, source.from, 1.0);
        finishColumn();
    }
}

void Circuit::buildLinearCoefficients(double vIn) noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(BuildRhs);

    // buildRightHandSide()'s terms, in its order, without the stamps.
    double* coefficient = linearTermCoefficient.data();

    if (inputIndex >= 0)
        *coefficient++ = vIn;

    for (const auto& c : capacitors)
        *coefficient++ = c.conductance * (c.vCapPrev + c.halfStepResistance * c.iPrev);

    for (const auto& l : inductors)
        *coefficient++ = -(l.iPrev + l.conductance * l.vPrev);

    for (const auto& source : voltageSources)
        *coefficient++ = sourceVoltage(source);

    for (const auto& source : currentSources)
        *coefficient++ = source.amps;
}

void Circuit::solveLinearTerms(double* CELINE_RESTRICT out) noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(LinearSolve);

    // A column at a time, four columns a pass. Every row still adds its terms
    // one by one in term order, so the answer is the dot product's to the bit,
    // but the rows are independent of each other and the inner loop vectorises.
    const int n = systemSize;
    const int terms = linearTermCount;
    const auto stride = static_cast<size_t>(n);
    const double* const CELINE_RESTRICT columns = linearTermColumns.data();
    const double* const CELINE_RESTRICT coefficients = linearTermCoefficient.data();

    int t = 0;

    if (terms >= 4)
    {
        const double* const CELINE_RESTRICT a = columns;
        const double* const CELINE_RESTRICT b = a + stride;
        const double* const CELINE_RESTRICT c = b + stride;
        const double* const CELINE_RESTRICT d = c + stride;
        const double ka = coefficients[0];
        const double kb = coefficients[1];
        const double kc = coefficients[2];
        const double kd = coefficients[3];

        for (int row = 0; row < n; ++row)
        {
            double sum = 0.0;
            sum += a[row] * ka;
            sum += b[row] * kb;
            sum += c[row] * kc;
            sum += d[row] * kd;
            out[row] = sum;
        }

        t = 4;
    }
    else
    {
        std::fill(out, out + n, 0.0);
    }

    for (; t + 4 <= terms; t += 4)
    {
        const double* const CELINE_RESTRICT a = columns + static_cast<size_t>(t) * stride;
        const double* const CELINE_RESTRICT b = a + stride;
        const double* const CELINE_RESTRICT c = b + stride;
        const double* const CELINE_RESTRICT d = c + stride;
        const double ka = coefficients[t];
        const double kb = coefficients[t + 1];
        const double kc = coefficients[t + 2];
        const double kd = coefficients[t + 3];

        for (int row = 0; row < n; ++row)
        {
            double sum = out[row];
            sum += a[row] * ka;
            sum += b[row] * kb;
            sum += c[row] * kc;
            sum += d[row] * kd;
            out[row] = sum;
        }
    }

    for (; t < terms; ++t)
    {
        const double* const CELINE_RESTRICT a = columns + static_cast<size_t>(t) * stride;
        const double ka = coefficients[t];

        for (int row = 0; row < n; ++row)
            out[row] += a[row] * ka;
    }
}

bool Circuit::writeBackSolution(bool checkConvergence) noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(WriteBack);

    bool converged = true;

    const int unknowns = numNodeUnknowns;
    const int* const rows = nodeOfRow.data();
    const double* const solved = work.data();
    double* const node = nodeVoltage.data();

    for (int row = 0; row < unknowns; ++row)
    {
        const auto n = static_cast<size_t>(rows[row]);
        const double v = solved[row];

        // DK decides convergence on the ports, not the nodes, so it asks for this
        // to be skipped -- it's a per-node abs, max and compare for an answer
        // nobody reads.
        if (checkConvergence)
        {
            const double previous = node[n];
            const double tolerance = convergenceAbsTolerance
                                   + convergenceRelTolerance * std::max(std::abs(previous), std::abs(v));

            if (std::abs(v - previous) > tolerance)
                converged = false;
        }

        node[n] = v;
    }

    // The branch currents follow linearly from the node voltages, so they don't
    // get a say in convergence -- once the voltages settle, these have too.
    for (size_t s = 0; s < voltageSources.size(); ++s)
        voltageSources[s].current = solved[static_cast<size_t>(numNodeUnknowns) + s];

    for (size_t a = 0; a < idealOpAmps.size(); ++a)
        idealOpAmps[a].current = solved[static_cast<size_t>(idealOpAmpRowOffset) + a];

    {
        int windingRow = transformerRowOffset;

        for (auto& t : transformers)
            for (int w = 0; w < t.windingCount; ++w)
                t.windings[w].current = solved[static_cast<size_t>(windingRow++)];
    }

    return converged;
}

void Circuit::applyReducedNewtonBackSubstitute(int k) noexcept
{
    // step = r - K_a z, four non-zero columns of K at a time (exact order).
    const int m = portCount;
    const int* const active = activeRows.data();
    const double* const CELINE_RESTRICT rhsActive = activeRhs.data();
    const double* const CELINE_RESTRICT impedanceByColumn = portImpedanceByColumn.data();
    double* const CELINE_RESTRICT step = portResidual.data();

    if (k < 4)
    {
        for (int j = 0; j < k; ++j)
        {
            const double z = rhsActive[j];
            if (z == 0.0)
                continue;

            const double* const CELINE_RESTRICT col = impedanceByColumn + active[j] * m;
            for (int p = 0; p < m; ++p)
                step[p] -= col[p] * z;
        }

        return;
    }

    const double* batchCols[4];
    double batchZ[4];
    int batch = 0;

    for (int j = 0; j < k; ++j)
    {
        const double z = rhsActive[j];
        if (z == 0.0)
            continue;

        batchCols[batch] = impedanceByColumn + active[j] * m;
        batchZ[batch] = z;

        if (++batch == 4)
        {
            const double* const CELINE_RESTRICT c0 = batchCols[0];
            const double* const CELINE_RESTRICT c1 = batchCols[1];
            const double* const CELINE_RESTRICT c2 = batchCols[2];
            const double* const CELINE_RESTRICT c3 = batchCols[3];
            const double z0 = batchZ[0], z1 = batchZ[1], z2 = batchZ[2], z3 = batchZ[3];

            for (int p = 0; p < m; ++p)
            {
                double s = step[p];
                s -= c0[p] * z0;
                s -= c1[p] * z1;
                s -= c2[p] * z2;
                s -= c3[p] * z3;
                step[p] = s;
            }

            batch = 0;
        }
    }

    for (int b = 0; b < batch; ++b)
    {
        const double* const CELINE_RESTRICT col = batchCols[b];
        const double z = batchZ[b];
        for (int p = 0; p < m; ++p)
            step[p] -= col[p] * z;
    }
}

int Circuit::solveReducedNewtonStep(bool tryReuseFactorisation) noexcept
{
    const int m = portCount;
    const int* const blockStart = portBlockStart.data();
    const int* const blockSize = portBlockSize.data();

    // Shamanskii polishing: reuse the cached LU factorisation of S = I + D_a K_a from the
    // previous iteration, paying only O(k^2) triangular substitution instead of O(k^3).
    if (tryReuseFactorisation && cachedActiveValid)
    {
        const int k = cachedActiveK;
        const int* const active = activeRows.data();
        const double* const CELINE_RESTRICT savedD = cachedActiveJacobian.data();
        const double* const CELINE_RESTRICT residual = portResidual.data();
        double* const CELINE_RESTRICT rhsActive = activeRhs.data();

        for (int i = 0; i < k; ++i)
        {
            const int row = active[i];
            const int first = blockStart[row];
            const int bSize = blockSize[row];
            const double* const slopes = savedD + i * CircuitComponents::maxPortsPerDevice;

            double y = 0.0;
            for (int c = 0; c < bSize; ++c)
                y += slopes[c] * residual[first + c];

            rhsActive[i] = y;
        }

        {
            CELINE_ENGINE_PROFILE_SCOPE(StepEliminate);
            activeSolver.solveInPlace(rhsActive, k);
        }

        lastActiveRowCount += k;
        applyReducedNewtonBackSubstitute(k);
        return 1;
    }

    cachedActiveValid = false;

    const double* const jacobian = portJacobian.data();
    const double* const impedance = portImpedance.data();
    const double* const columnMax = portImpedanceColumnMax.data();
    int* const active = activeRows.data();
    int k = 0;

    for (int r = 0; r < m; ++r)
    {
        const int first = blockStart[r];
        const double* const jacobianRow = jacobian + r * m;
        double largest = 0.0;

        for (int c = first; c < first + blockSize[r]; ++c)
        {
            const double magnitude = std::abs(jacobianRow[c]);

            if (magnitude > largest)
                largest = magnitude;
        }

        if (largest * columnMax[r] >= activeRowThreshold)
            active[k++] = r;
    }

    // Past about 85% of the rows, the k x k solve and the products around it
    // cost more than factorising J outright (k^3/3 + 2mk against m^3/3), so the
    // full step is taken instead. A transistor circuit, whose junctions all
    // conduct, never gets here.
    if (k * 20 > portCount * 17)
        return 0;

    lastActiveRowCount += k;

    if (k == 0)
        return 1; // J is the identity: the residual is the step

    // For large systems (k >= shamanskiiMinK), assemble directly into activeSolver.data()
    // so the LU factorisation can be reused by subsequent polishing iterations.
    const bool keepFactors = k >= shamanskiiMinK;
    double* const CELINE_RESTRICT system = keepFactors ? activeSolver.data() : activeSystem.data();
    double* const CELINE_RESTRICT rhsActive = activeRhs.data();
    const double* const CELINE_RESTRICT residual = portResidual.data();

    if (k < 6)
    {
        for (int i = 0; i < k; ++i)
        {
            const int row = active[i];
            const int first = blockStart[row];
            const int end = first + blockSize[row];
            const double* const CELINE_RESTRICT jacobianRow = jacobian + row * m;
            double* const CELINE_RESTRICT systemRow = system + i * k;
            double y = 0.0;

            for (int j = 0; j < k; ++j)
                systemRow[j] = 0.0;

            for (int c = first; c < end; ++c)
            {
                const double slope = jacobianRow[c];
                if (slope == 0.0)
                    continue;

                y += slope * residual[c];
                const double* const CELINE_RESTRICT impedanceRow = impedance + c * m;
                for (int j = 0; j < k; ++j)
                    systemRow[j] += slope * impedanceRow[active[j]];
            }

            systemRow[i] += 1.0;
            rhsActive[i] = y;
        }
    }
    else
    {
        double* const CELINE_RESTRICT scratch = activeImpedanceScratch.data();
        double* const CELINE_RESTRICT savedD = cachedActiveJacobian.data();
        int cachedBlockFirst = -1;

        for (int i = 0; i < k; ++i)
        {
            const int row = active[i];
            const int first = blockStart[row];
            const int bSize = blockSize[row];
            const double* const CELINE_RESTRICT jacobianRow = jacobian + row * m;
            double* const CELINE_RESTRICT systemRow = system + i * k;
            double y = 0.0;

            if (first != cachedBlockFirst)
            {
                cachedBlockFirst = first;
                for (int c = 0; c < bSize; ++c)
                {
                    const double* const CELINE_RESTRICT impedanceRow = impedance + (first + c) * m;
                    double* const CELINE_RESTRICT gathered = scratch + c * k;
                    for (int j = 0; j < k; ++j)
                        gathered[j] = impedanceRow[active[j]];
                }
            }

            const double* rowsPtr[CircuitComponents::maxPortsPerDevice];
            double slopes[CircuitComponents::maxPortsPerDevice];
            int nz = 0;

            for (int c = 0; c < bSize; ++c)
            {
                const double slope = jacobianRow[first + c];
                if (keepFactors)
                    savedD[i * CircuitComponents::maxPortsPerDevice + c] = slope;
                if (slope == 0.0)
                    continue;

                y += slope * residual[first + c];
                rowsPtr[nz] = scratch + c * k;
                slopes[nz] = slope;
                ++nz;
            }

            if (nz == 0)
            {
                std::fill_n(systemRow, k, 0.0);
            }
            else if (nz == 1)
            {
                const double* const CELINE_RESTRICT g0 = rowsPtr[0];
                const double s0 = slopes[0];
                for (int j = 0; j < k; ++j)
                    systemRow[j] = 0.0 + s0 * g0[j];
            }
            else if (nz == 2)
            {
                const double* const CELINE_RESTRICT g0 = rowsPtr[0];
                const double* const CELINE_RESTRICT g1 = rowsPtr[1];
                const double s0 = slopes[0];
                const double s1 = slopes[1];
                for (int j = 0; j < k; ++j)
                {
                    double sum = 0.0;
                    sum += s0 * g0[j];
                    sum += s1 * g1[j];
                    systemRow[j] = sum;
                }
            }
            else
            {
                const double* const CELINE_RESTRICT g0 = rowsPtr[0];
                const double* const CELINE_RESTRICT g1 = rowsPtr[1];
                const double* const CELINE_RESTRICT g2 = rowsPtr[2];
                const double s0 = slopes[0];
                const double s1 = slopes[1];
                const double s2 = slopes[2];
                for (int j = 0; j < k; ++j)
                {
                    double sum = 0.0;
                    sum += s0 * g0[j];
                    sum += s1 * g1[j];
                    sum += s2 * g2[j];
                    systemRow[j] = sum;
                }

                for (int idx = 3; idx < nz; ++idx)
                {
                    const double* const CELINE_RESTRICT gi = rowsPtr[idx];
                    const double si = slopes[idx];
                    for (int j = 0; j < k; ++j)
                        systemRow[j] += si * gi[j];
                }
            }

            systemRow[i] += 1.0;
            rhsActive[i] = y;
        }
    }

    {
        CELINE_ENGINE_PROFILE_SCOPE(StepEliminate);

        if (keepFactors)
        {
            if (! activeSolver.factorise(k))
                return -1;

            activeSolver.solveInPlace(rhsActive, k);
            cachedActiveK = k;
            cachedActiveValid = true;
            cachedActiveDrift = 0.0;
        }
        else if (! CelineEngine::DenseSolver::eliminateAndSolve(system, rhsActive, k))
        {
            return -1;
        }
    }

    applyReducedNewtonBackSubstitute(k);
    return 1;
}

void Circuit::computePortResidual() noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(Residual);

    // F(v) = v - vOpen + K i(v),  J = I + K di/dv
    //
    // K i four non-zero columns at a time: same subtraction order, so the same
    // answer to the bit, with a quarter the loads and stores on `residual`.
    const int m = portCount;
    const double* const CELINE_RESTRICT openVoltage = portOpenVoltage.data();
    const double* const CELINE_RESTRICT voltage = portVoltage.data();
    const double* const CELINE_RESTRICT current = portCurrent.data();
    const double* const CELINE_RESTRICT byColumn = portImpedanceByColumn.data();
    double* const CELINE_RESTRICT residual = portResidual.data();

    if (m < 4)
    {
        for (int p = 0; p < m; ++p)
            residual[p] = openVoltage[p] - voltage[p];

        for (int q = 0; q < m; ++q)
        {
            const double iq = current[q];
            if (iq == 0.0)
                continue;

            const double* const CELINE_RESTRICT col = byColumn + static_cast<size_t>(q) * static_cast<size_t>(m);
            for (int p = 0; p < m; ++p)
                residual[p] -= col[p] * iq;
        }

        return;
    }

    const double* batchCols[4];
    double batchI[4];
    int batch = 0;
    bool initialized = false;

    for (int q = 0; q < m; ++q)
    {
        const double iq = current[q];
        if (iq == 0.0)
            continue;

        batchCols[batch] = byColumn + static_cast<size_t>(q) * static_cast<size_t>(m);
        batchI[batch] = iq;

        if (++batch == 4)
        {
            const double* const CELINE_RESTRICT c0 = batchCols[0];
            const double* const CELINE_RESTRICT c1 = batchCols[1];
            const double* const CELINE_RESTRICT c2 = batchCols[2];
            const double* const CELINE_RESTRICT c3 = batchCols[3];
            const double i0 = batchI[0], i1 = batchI[1], i2 = batchI[2], i3 = batchI[3];

            if (! initialized)
            {
                for (int p = 0; p < m; ++p)
                {
                    double r = openVoltage[p] - voltage[p];
                    r -= c0[p] * i0;
                    r -= c1[p] * i1;
                    r -= c2[p] * i2;
                    r -= c3[p] * i3;
                    residual[p] = r;
                }
                initialized = true;
            }
            else
            {
                for (int p = 0; p < m; ++p)
                {
                    double r = residual[p];
                    r -= c0[p] * i0;
                    r -= c1[p] * i1;
                    r -= c2[p] * i2;
                    r -= c3[p] * i3;
                    residual[p] = r;
                }
            }

            batch = 0;
        }
    }

    if (! initialized)
        for (int p = 0; p < m; ++p)
            residual[p] = openVoltage[p] - voltage[p];

    for (int b = 0; b < batch; ++b)
    {
        const double* const CELINE_RESTRICT col = batchCols[b];
        const double iq = batchI[b];
        for (int p = 0; p < m; ++p)
            residual[p] -= col[p] * iq;
    }
}

bool Circuit::solveNewtonStep(bool tryReuseFactorisation) noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(StepSolve);

    // Solve J step = residual: through the current rows that matter when few
    // enough do, otherwise through the whole of J. Either way it is Newton's
    // step to the same root.
    const int reduced = reduceNewtonStep ? solveReducedNewtonStep(tryReuseFactorisation) : 0;

    if (reduced != 0)
        return reduced > 0;

    cachedActiveValid = false;
    return solveFullNewtonStep();
}

bool Circuit::solveFullNewtonStep() noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(FullStep);

    // J = I + K * di/dv, a column at a time. di/dv is block diagonal, so
    // column q only draws on K's columns for the ports inside q's own
    // device -- two or three of them -- and each is a run down every row
    // at once. Summed in the same order the row-at-a-time form used, so
    // the same answer to the bit.
    double* const CELINE_RESTRICT jacobian = portSolver.data();
    const auto m = static_cast<size_t>(portCount);
    const double* const CELINE_RESTRICT jacobianByRow = portJacobian.data();
    const double* const CELINE_RESTRICT impedanceByColumn = portImpedanceByColumn.data();
    double* const CELINE_RESTRICT column = portJacobianColumn.data();

    for (const auto& [firstPort, blockSize] : deviceBlocks)
    {
        for (int q = firstPort; q < firstPort + blockSize; ++q)
        {
            const double* impCols[CircuitComponents::maxPortsPerDevice];
            double slopes[CircuitComponents::maxPortsPerDevice];
            int nz = 0;

            for (int r = firstPort; r < firstPort + blockSize; ++r)
            {
                const double slope = jacobianByRow[static_cast<size_t>(r) * m + static_cast<size_t>(q)];
                if (slope == 0.0)
                    continue;

                impCols[nz] = impedanceByColumn + static_cast<size_t>(r) * m;
                slopes[nz] = slope;
                ++nz;
            }

            if (nz == 0)
            {
                std::fill(column, column + m, 0.0);
            }
            else if (nz == 1)
            {
                const double* const CELINE_RESTRICT k0 = impCols[0];
                const double s0 = slopes[0];
                for (size_t p = 0; p < m; ++p)
                    column[p] = 0.0 + k0[p] * s0;
            }
            else if (nz == 2)
            {
                const double* const CELINE_RESTRICT k0 = impCols[0];
                const double* const CELINE_RESTRICT k1 = impCols[1];
                const double s0 = slopes[0];
                const double s1 = slopes[1];
                for (size_t p = 0; p < m; ++p)
                {
                    double sum = 0.0;
                    sum += k0[p] * s0;
                    sum += k1[p] * s1;
                    column[p] = sum;
                }
            }
            else
            {
                const double* const CELINE_RESTRICT k0 = impCols[0];
                const double* const CELINE_RESTRICT k1 = impCols[1];
                const double* const CELINE_RESTRICT k2 = impCols[2];
                const double s0 = slopes[0];
                const double s1 = slopes[1];
                const double s2 = slopes[2];
                for (size_t p = 0; p < m; ++p)
                {
                    double sum = 0.0;
                    sum += k0[p] * s0;
                    sum += k1[p] * s1;
                    sum += k2[p] * s2;
                    column[p] = sum;
                }

                for (int idx = 3; idx < nz; ++idx)
                {
                    const double* const CELINE_RESTRICT ki = impCols[idx];
                    const double si = slopes[idx];
                    for (size_t p = 0; p < m; ++p)
                        column[p] += ki[p] * si;
                }
            }

            for (size_t p = 0; p < m; ++p)
                jacobian[p * m + static_cast<size_t>(q)] = column[p];

            jacobian[static_cast<size_t>(q) * m + static_cast<size_t>(q)] += 1.0;
        }
    }

    // Built for this one solve and rebuilt next iteration, so factorised
    // and solved in one pass.
    return portSolver.factoriseAndSolve(portResidual.data());
}

bool Circuit::newtonOnPorts(int maxIterations, int& iterations) noexcept
{
    // Convergence is tested at the top of the loop rather than the bottom, so
    // that when it exits the port currents were evaluated at the very port
    // voltages it's exiting with. Testing at the bottom would leave the two one
    // step out of step, and the recovery in solveWithDk() would then push
    // slightly stale currents back into the circuit.
    int iteration = 0;
    bool converged = false;
    bool stepWasSmall = false;

    // Hoisted once: see the note in computePortResidual() on why every
    // std::vector member has to be reached through a local pointer to keep the
    // compiler from reloading its data() out of `this` on every element.
    const int m = portCount;
    double* const voltage = portVoltage.data();
    const double* const residual = portResidual.data();

    // A circuit that can never reuse a linearisation (one with a MOSFET) keeps
    // no key either, so it runs exactly the loop it ran before there was one.
    const bool cacheable = reuseLinearisation && linearisationIsPure;

    // Inter- and intra-sample Shamanskii polishing: reuse the cached LU factorisation
    // of S = I + D_a K_a while port voltages remain within 25 mV of the point where S
    // was factorised. On sharp semiconductor junctions that stays inside Vt, and on
    // valves it carries across polishing steps and into the next sample's first step.
    constexpr double maxFactorDrift = 0.025;
    int reuseStreak = 0;
    double prevStepMax = 1.0e30;

    while (iteration < maxIterations)
    {
        ++iteration;

        // Limit and linearise -- unless this iteration starts from exactly the
        // point the devices were last linearised at with the limiters at rest
        // there, which is where every sample's first iteration starts. See
        // "Linearisation cache" in Engine.h.
        bool limited = false;

        const bool fastMathNow = CircuitComponents::FastMath::isEnabled();
        const bool reuse = cacheable
                        && portLinearisationValid
                        && portLinearisedFastMath == fastMathNow
                        && std::memcmp(voltage, portLinearisedVoltage.data(), static_cast<size_t>(m) * sizeof(double)) == 0;

        if (! reuse)
        {
            limited = limitPortVoltages();
            linearisePorts();

            // Only a limiter that left every voltage alone has its memory at
            // this point, which is what makes these voltages the whole key.
            if (cacheable && ! limited)
            {
                std::copy(voltage, voltage + m, portLinearisedVoltage.data());
                portLinearisedFastMath = fastMathNow;
                portLinearisationValid = true;
            }
        }

        computePortResidual();

        if (stepWasSmall && ! limited)
        {
            bool residualSmall = true;

            for (int p = 0; p < m; ++p)
            {
                const double v = voltage[p];

                if (std::abs(residual[p]) > convergenceAbsTolerance + convergenceRelTolerance * std::abs(v))
                {
                    residualSmall = false;
                    break;
                }
            }

            if (residualSmall)
            {
                converged = true;
                break;
            }
        }

        const bool reuseFactors = cachedActiveValid && ! limited
                               && reuseStreak < 2 && cachedActiveDrift < maxFactorDrift;

        if (! solveNewtonStep(reuseFactors))
        {
            cachedActiveValid = false;
            iterations += iteration;
            return false;
        }

        stepWasSmall = true;
        double stepMax = 0.0;
        for (int p = 0; p < m; ++p)
        {
            const double step = residual[p];
            const double absStep = std::abs(step);
            if (absStep > stepMax)
                stepMax = absStep;

            const double v = voltage[p] + step;

            if (absStep > convergenceAbsTolerance + convergenceRelTolerance * std::abs(v))
                stepWasSmall = false;

            voltage[p] = v;
        }

        cachedActiveDrift += stepMax;

        if (reuseFactors)
        {
            ++reuseStreak;
            // If a reused-Jacobian step did not contract rapidly, force a fresh
            // factorisation on the next iteration.
            if (iteration > 1 && stepMax >= 0.5 * prevStepMax)
                cachedActiveValid = false;
        }
        else
        {
            reuseStreak = 0;
        }

        prevStepMax = stepMax;
    }

    iterations += iteration;
    return converged;
}

bool Circuit::solveWithDk(double vIn) noexcept
{
    const auto n = static_cast<size_t>(systemSize);

    // Step one: solve the circuit as if the nonlinear devices weren't there.
    // One dense product of the precomputed columns with this sample's
    // coefficients -- the same solve, taken through the terms it is a sum of.
    solveLinearTerms(linearSolution.data());

    for (int p = 0; p < portCount; ++p)
    {
        const int ra = portRowA[static_cast<size_t>(p)];
        const int rb = portRowB[static_cast<size_t>(p)];

        double v = portInputCoupling[static_cast<size_t>(p)] * vIn;
        if (ra >= 0)
            v += linearSolution[static_cast<size_t>(ra)];
        if (rb >= 0)
            v -= linearSolution[static_cast<size_t>(rb)];

        portOpenVoltage[static_cast<size_t>(p)] = v;
    }

    // Where this sample starts from: the last sample's answer, which is also
    // where continuation below walks from if Newton cannot get here directly.
    std::copy(portVoltage.begin(), portVoltage.end(), portVoltageStart.begin());

    // Step two: Newton on the ports alone. v carries over from the previous
    // sample, which is why this usually takes two or three passes.
    int iterations = 0;
    lastActiveRowCount = 0;
    bool converged = newtonOnPorts(firstAttemptIterations, iterations);

    // Continuation. Between one sample and the next, all that changes in the
    // port equations is vOpen -- K and the devices hold -- and the sample
    // began from the answer to the last one. So when Newton cannot get from
    // there to here in one go, it is walked there: back to where the sample
    // started, then towards this sample's vOpen in sub-steps, each starting
    // close to its own answer. The last sub-step is this sample's own
    // equation, so the answer is the one a plain solve converging would have
    // found; only the route differs.
    //
    // A valve driven into grid current turns over -- its plate current's slope
    // against the grid changes sign within a fraction of a volt -- and two such
    // stages coupled through a 100k-odd plate load (a gain stage DC-coupled to
    // a cathode follower, as in most high-gain preamps) leave Newton a
    // straight-line model good for a few tens of millivolts. And where a grid
    // crosses the onset of grid current its conductance falls from tens of
    // kilohms to nothing within millivolts, which with a cascade's gain behind
    // it Newton orbits rather than settles on. On a Diezel and a
    // Dual Rectifier preamp it cycled or crawled to the iteration cap on
    // samples a guitar plays constantly, and each one it gave up on came out
    // as a click. With this, none do. Damping the step instead was measured
    // too: it made every sample on those sheets pay to save the few.
    //
    // The starting point's own vOpen is recomputed rather than remembered: the
    // DK equation v = vOpen - K i(v), read backwards, gives the vOpen the start
    // solves exactly, even if the sample before had itself given up.
    //
    // Inside a run of held samples it is skipped except every
    // heldRetryInterval-th: see there.
    if (! converged && heldInARow % heldRetryInterval == 0)
    {
        const auto m = static_cast<size_t>(portCount);

        std::copy(portOpenVoltage.begin(), portOpenVoltage.end(), portOpenTarget.begin());
        std::copy(portVoltageStart.begin(), portVoltageStart.end(), portVoltage.begin());
        linearisePorts();

        for (size_t p = 0; p < m; ++p)
        {
            double open = portVoltageStart[p];
            for (size_t q = 0; q < m; ++q)
                open += portImpedance[p * m + q] * portCurrent[q];
            portOpenStart[p] = open;
        }

        // Adaptive: a sub-step that converges is kept and the next one is
        // twice as long; one that does not is retried from the last that did,
        // half as long. The small steps go only where the trouble is. No step
        // runs past the end of the sample, so a last step that fails is tried
        // again shorter -- not again from the same point, which can only fail
        // the same way.
        settleLimiters(portVoltageStart);
        std::copy(portVoltageStart.begin(), portVoltageStart.end(), portVoltageReached.begin());

        const int budget = iterations + continuationBudget;
        double reached = 0.0;
        double stride = 0.25;

        while (reached < 1.0 && stride >= minContinuationStride && iterations < budget)
        {
            const bool lastStep = stride >= 1.0 - reached;
            if (lastStep)
                stride = 1.0 - reached;

            const double t = lastStep ? 1.0 : reached + stride;
            for (size_t p = 0; p < m; ++p)
                portOpenVoltage[p] = portOpenStart[p] + t * (portOpenTarget[p] - portOpenStart[p]);

            if (newtonOnPorts(continuationIterations, iterations))
            {
                reached = t;
                stride *= 2.0;
                std::copy(portVoltage.begin(), portVoltage.end(), portVoltageReached.begin());
            }
            else
            {
                stride *= 0.5;
                settleLimiters(portVoltageReached);
            }
        }

        converged = reached >= 1.0;
        std::copy(portOpenTarget.begin(), portOpenTarget.end(), portOpenVoltage.begin());
    }

    lastIterationCount = iterations;

    // A sample that did not converge is not kept -- see process(). Newton is
    // put back where the sample began, so the next one starts from the last
    // answer that was right rather than from wherever this one gave up, and
    // nothing is written to the nodes.
    if (! converged)
    {
        std::copy(portVoltageStart.begin(), portVoltageStart.end(), portVoltage.begin());
        settleLimiters(portVoltageStart);
        cachedActiveValid = false;
        return false;
    }

    // Step three: put the converged device currents back into the circuit.
    // z = zLinear - W i, four non-zero columns at a time (exact order).
    {
        const double* const CELINE_RESTRICT linear = linearSolution.data();
        double* const CELINE_RESTRICT target = work.data();
        const double* const CELINE_RESTRICT current = portCurrent.data();
        const double* const CELINE_RESTRICT transfer = portTransfer.data();

        if (portCount < 4)
        {
            std::copy(linear, linear + n, target);

            for (int p = 0; p < portCount; ++p)
            {
                const double i = current[p];
                if (i == 0.0)
                    continue;

                const double* const CELINE_RESTRICT col = transfer + static_cast<size_t>(p) * n;
                for (size_t row = 0; row < n; ++row)
                    target[row] -= col[row] * i;
            }
        }
        else
        {
        const double* batchCols[4];
        double batchI[4];
        int batch = 0;
        bool initialized = false;

        for (int p = 0; p < portCount; ++p)
        {
            const double i = current[p];
            if (i == 0.0)
                continue;

            batchCols[batch] = transfer + static_cast<size_t>(p) * n;
            batchI[batch] = i;

            if (++batch == 4)
            {
                const double* const CELINE_RESTRICT c0 = batchCols[0];
                const double* const CELINE_RESTRICT c1 = batchCols[1];
                const double* const CELINE_RESTRICT c2 = batchCols[2];
                const double* const CELINE_RESTRICT c3 = batchCols[3];
                const double i0 = batchI[0], i1 = batchI[1], i2 = batchI[2], i3 = batchI[3];

                if (! initialized)
                {
                    for (size_t row = 0; row < n; ++row)
                    {
                        double z = linear[row];
                        z -= c0[row] * i0;
                        z -= c1[row] * i1;
                        z -= c2[row] * i2;
                        z -= c3[row] * i3;
                        target[row] = z;
                    }
                    initialized = true;
                }
                else
                {
                    for (size_t row = 0; row < n; ++row)
                    {
                        double z = target[row];
                        z -= c0[row] * i0;
                        z -= c1[row] * i1;
                        z -= c2[row] * i2;
                        z -= c3[row] * i3;
                        target[row] = z;
                    }
                }

                batch = 0;
            }
        }

        if (! initialized)
            std::copy(linear, linear + n, target);

        for (int b = 0; b < batch; ++b)
        {
            const double* const CELINE_RESTRICT col = batchCols[b];
            const double i = batchI[b];
            for (size_t row = 0; row < n; ++row)
                target[row] -= col[row] * i;
        }
        }
    }

    writeBackSolution(false);
    return true;
}

bool Circuit::runFullNewton(const double* baseMatrix, const double* baseRhs) noexcept
{
    if (systemSize == 0)
    {
        lastIterationCount = 0;
        return true;
    }

    const auto matrixElements = static_cast<size_t>(systemSize) * static_cast<size_t>(systemSize);
    const auto vectorElements = static_cast<size_t>(systemSize);

    if (! isNonlinear())
    {
        std::copy_n(baseMatrix, matrixElements, newtonSolver.data());
        std::copy_n(baseRhs, vectorElements, work.data());

        // Solved once and rebuilt next time: no factors kept for later solves.
        if (! newtonSolver.factoriseAndSolve(work.data()))
            return false;

        writeBackSolution();
        lastIterationCount = 1;
        return true;
    }

    int iteration = 0;
    bool converged = false;

    while (iteration < maxNewtonIterations && ! converged)
    {
        ++iteration;

        std::copy_n(baseMatrix, matrixElements, newtonSolver.data());
        std::copy_n(baseRhs, vectorElements, work.data());

        readPortVoltagesFromNodes();
        const bool limited = limitPortVoltages();
        linearisePorts();
        stampPorts(newtonSolver.data(), work.data());

        // A Jacobian is used for one solve, so the factors solveInPlace() would
        // need are never built.
        if (! newtonSolver.factoriseAndSolve(work.data()))
            return false;

        // A step the limiter had to damp isn't a converged one, however small the
        // resulting voltage change looked.
        converged = writeBackSolution() && ! limited;
    }

    lastIterationCount = iteration;
    return converged;
}

void Circuit::solveOperatingPoint() noexcept
{
    const CircuitComponents::FastMath::ScopedOverride fastMathScope(fastMathMode);

    operatingPointConverged = true;

    if (systemSize == 0)
        return;

    // Nothing moves at the bias point, so no stored charge is moving either:
    // the diodes solve as their static curves, and have their charge seeded
    // from the answer below.
    for (auto& d : diodes)
        d.transitScale = 0.0;

    // No signal at the input while we find the resting state.
    nodeVoltage[static_cast<size_t>(groundIndex)] = 0.0;
    if (inputIndex >= 0)
        nodeVoltage[static_cast<size_t>(inputIndex)] = 0.0;

    buildDcSystem(1.0);

    if (! runFullNewton(dcMatrix.data(), dcRhs.data()))
    {
        // Source stepping. Newton needs a starting guess in the right
        // neighbourhood, and for a biased transistor stage "everything at 0 V"
        // isn't: the supply is the whole reason any current flows. So bring the
        // supplies up from zero in steps, each solve warm-starting from the last.
        // At zero supply the answer is trivially zero volts everywhere, and each
        // step moves the operating point a little, so Newton always starts close.
        clearState();
        nodeVoltage[static_cast<size_t>(groundIndex)] = 0.0;
        if (inputIndex >= 0)
            nodeVoltage[static_cast<size_t>(inputIndex)] = 0.0;

        for (int step = 1; step <= sourceSteppingSteps; ++step)
        {
            buildDcSystem(static_cast<double>(step) / sourceSteppingSteps);
            operatingPointConverged = runFullNewton(dcMatrix.data(), dcRhs.data());
        }
    }

    // Seed the companion models from the operating point: a capacitor holds its
    // DC voltage and passes no current, an inductor drops no voltage and carries
    // whatever current the short was passing.
    reversedCapacitorCount = 0;

    for (auto& c : capacitors)
    {
        c.vCapPrev = nodeVoltage[static_cast<size_t>(c.a)] - nodeVoltage[static_cast<size_t>(c.b)];
        c.iPrev = 0.0; // no current at DC, so no ESR drop to separate out

        // An electrolytic sitting backwards is a build error, not a sound.
        if (c.polarised && c.vCapPrev < -reverseBiasTolerance)
            ++reversedCapacitorCount;
    }

    for (auto& l : inductors)
    {
        const double v = nodeVoltage[static_cast<size_t>(l.a)] - nodeVoltage[static_cast<size_t>(l.b)];
        l.vPrev = 0.0;
        l.iPrev = dcInductorConductance * v;
    }

    // Seed the port voltages too, so the first audio sample's Newton starts from
    // the operating point rather than from nothing.
    readPortVoltagesFromNodes();

    // And the diodes' stored charge: whatever they carry at rest is charge they
    // already hold, not charge the first sample has to supply.
    for (auto& d : diodes)
    {
        d.transitScale = d.model.transitTime / dt;

        if (d.transitScale > 0.0)
            d.chargeCurrentPrevious = CircuitComponents::chargeCurrent(
                d, nodeVoltage[static_cast<size_t>(d.anode)] - nodeVoltage[static_cast<size_t>(d.cathode)]);
    }

    // Both of those are what a diode's linearise() reads.
    invalidatePortLinearisation();

    // Keep an O(N) snapshot for audio-thread resets (resetToOperatingPoint()).
    captureOperatingPointSnapshot();
}

//==============================================================================
// Per-sample processing
//==============================================================================

void Circuit::buildRightHandSide(double vIn) noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(BuildRhs);

    // Nothing in the cached system contributes a constant term: a source's
    // voltage is added below so it can vary, and the only other known node is
    // ground at 0 V. So the vector starts empty rather than from a stored one,
    // and the handful of rows vIn reaches are added individually.
    std::fill(rhs.begin(), rhs.end(), 0.0);

    double* rhsVector = rhs.data();

    for (const auto& [row, coefficient] : inputCouplingRows)
        rhsVector[row] += coefficient * vIn;

    for (size_t s = 0; s < voltageSources.size(); ++s)
        rhsVector[static_cast<size_t>(numNodeUnknowns) + s] += sourceVoltage(voltageSources[s]);

    for (const auto& c : capacitors)
        stampCurrentSource(rhsVector, c.a, c.b,
                           c.conductance * (c.vCapPrev + c.halfStepResistance * c.iPrev));

    for (const auto& l : inductors)
        stampCurrentSource(rhsVector, l.a, l.b, -(l.iPrev + l.conductance * l.vPrev));

    for (const auto& source : currentSources)
        stampCurrentSource(rhsVector, source.to, source.from, source.amps);
}

void Circuit::advanceSources() noexcept
{
    // A step is under a whole turn, so one subtraction wraps it exactly. A plain
    // supply's step is zero and leaves it where it is.
    for (auto& source : voltageSources)
    {
        source.turn += source.turnsPerSample;

        if (source.turn >= 1.0)
            source.turn -= 1.0;
    }
}

void Circuit::updateReactiveState() noexcept
{
    CELINE_ENGINE_PROFILE_SCOPE(Reactive);

    advanceSources();

    const double* const node = nodeVoltage.data();

    for (auto& c : capacitors)
    {
        const double v = node[static_cast<size_t>(c.a)] - node[static_cast<size_t>(c.b)];
        const double vEquivalent = c.vCapPrev + c.halfStepResistance * c.iPrev;

        c.iPrev = c.conductance * (v - vEquivalent);

        // The capacitance itself only sees what's left after the ESR drop.
        c.vCapPrev = v - c.iPrev * c.esrOhms;
    }

    for (auto& l : inductors)
    {
        const double v = node[static_cast<size_t>(l.a)] - node[static_cast<size_t>(l.b)];
        const double ieq = -(l.iPrev + l.conductance * l.vPrev);

        l.iPrev = l.conductance * v - ieq;
        l.vPrev = v;
    }

    // The charge a slow diode holds at the end of this sample is what the next
    // one starts from. One exponential per such diode; the rest skip it. That
    // charge is something the next linearise() reads, so the linearisation this
    // sample ended on is not one the next can reuse.
    for (auto& d : diodes)
        if (d.transitScale > 0.0)
        {
            d.chargeCurrentPrevious = CircuitComponents::chargeCurrent(
                d, node[static_cast<size_t>(d.anode)] - node[static_cast<size_t>(d.cathode)]);
            invalidatePortLinearisation();
        }
}

float Circuit::process(float vIn)
{
    CELINE_ENGINE_PROFILE_SCOPE(ProcessTotal);

    const CircuitComponents::FastMath::ScopedOverride fastMathScope(fastMathMode);

    jassert(inputIndex >= 0 && outputIndex >= 0);    // call setInputNode()/setOutputNode() first
    jassert(rowOfNode.size() == nodeIndices.size()); // netlist grew since prepare() -- call prepare() again

    // Sanitise non-finite input from upstream plugins before it enters the solver:
    // otherwise a single NaN either wipes the DC operating point via clearState()
    // or silently poisons capacitors in a decoupled input stage. Not std::isfinite,
    // which Release's fast math folds to true: see Components/Finite.h.
    if (! CircuitComponents::Finite::isFinite(vIn))
        vIn = 0.0f;

    // Only on an actual value or topology change. Retrying on a failed
    // factorisation instead -- which is what `|| ! factorisationValid` did --
    // rebuilds an identical matrix and fails identically, once per sample: a
    // full O(n^3) stamp and factorise, 48000 times a second, all of it doomed.
    // The guard below already returns silence for that case, so the retry never
    // bought anything. linearDirty starts true and every setter re-sets it, so
    // no legitimate rebuild is skipped by this.
    if (linearDirty)
        rebuildLinearSystem();

    if (systemSize == 0 || ! factorisationValid)
        return 0.0f;

    nodeVoltage[static_cast<size_t>(inputIndex)] = vIn;

    // Full Newton needs the right-hand side itself; the other two paths need
    // only what each of its terms is worth this sample (see LinearTerms).
    if (usesLinearTerms())
        buildLinearCoefficients(vIn);
    else
        buildRightHandSide(vIn);

    bool held = false;

    if (portCount == 0)
    {
        // Purely linear: the factorisation is still good, so this is just the
        // product of the precomputed term columns with this sample's
        // coefficients (solveLinearTerms()). Nothing iterates, so there is no
        // convergence to test -- asking for it would cost a per-node abs, max
        // and compare on every sample for an answer that is discarded.
        solveLinearTerms(work.data());
        writeBackSolution(false);
        lastIterationCount = 1;
    }
    else if (activeStrategy == SolverStrategy::DiscreteK)
    {
        held = ! solveWithDk(vIn);
    }
    else
    {
        // Full Newton iterates on the node voltages themselves, so holding
        // needs a copy of them. These are the small circuits (no more unknowns
        // than ports), so it is a handful of doubles.
        std::copy(nodeVoltage.begin(), nodeVoltage.end(), heldNodeVoltage.begin());

        if (! runFullNewton(linearMatrix.data(), rhs.data()))
        {
            std::copy(heldNodeVoltage.begin(), heldNodeVoltage.end(), nodeVoltage.begin());
            readPortVoltagesFromNodes();
            std::copy(portVoltage.begin(), portVoltage.end(), portVoltageStart.begin());
            settleLimiters(portVoltageStart);
            held = true;
        }
    }

    // A sample that did not converge is held: the nodes, the capacitors, the
    // inductors and the stored charge stay as the last sample left them, and
    // the output repeats it. What Newton had when it gave up is not a voltage
    // the circuit can have -- written back, it went into the capacitors too,
    // so one bad sample became the next one's starting point and the output
    // read 1e27-1e38 V for a second or more (GitHub issue 5). SPICE never keeps
    // a point that did not converge either; it has a shorter step to retry
    // with, which a fixed sample rate does not. Held, a failure is one repeated
    // sample, and it is still counted.
    if (held)
    {
        ++nonConvergenceCount;
        ++heldInARow;
        advanceSources();
    }
    else
    {
        heldInARow = 0;
        updateReactiveState();
    }

    const auto out = static_cast<float>(nodeVoltage[static_cast<size_t>(outputIndex)] - outputOffset);

    // A non-finite sample means the solve came apart; drop the state rather than
    // let a NaN propagate into the host for the rest of the session.
    if (! CircuitComponents::Finite::isFinite(out))
    {
        clearState();
        return 0.0f;
    }

    return out;
}

void Circuit::process(float* samples, int numSamples)
{
    for (int i = 0; i < numSamples; ++i)
        samples[i] = process(samples[i]);
}
