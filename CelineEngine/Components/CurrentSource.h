#pragma once

#include "Types.h"

namespace CircuitComponents
{
    //==========================================================================
    /**
        An ideal current source: a fixed current, whatever voltage it takes to
        drive it.

        The dual of VoltageSource, and the opposite of it in the nodal
        formulation: a source of current *is* what a row of G·V = I asks about,
        so it adds no row and no conductance, only a constant term on the
        right-hand side -- `amps` into `to`, the same out of `from`.

        `amps` flows through the source from `from` to `to`, and so leaves it at
        `to` into the circuit: SPICE's `I from to amps`. Into a resistor from
        `to` to ground, with `from` grounded, it sets V(to) = amps * R.

        A current source with nowhere for its current to go -- an open circuit,
        or only capacitors -- drives its node as far as the solver's gmin lets
        it, which is volts by the billion: the circuit's problem, as it would be
        on a bench.
    */
    struct CurrentSource
    {
        NodeIndex from, to;

        /** In amps. */
        double amps;
    };
} // namespace CircuitComponents
