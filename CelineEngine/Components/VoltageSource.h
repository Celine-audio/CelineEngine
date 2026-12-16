#pragma once

#include "Types.h"

#include <cmath>
#include <numbers>

namespace CircuitComponents
{
    /** The shape of a source's time-varying part. Every shape starts at phase 0
        and runs in step with the sine: the triangle rises through zero with it
        and peaks at the same moment, the square is high for the sine's positive
        half. Not band-limited: a square steps on the nearest sample, which is
        what an LFO wants and why it is not an audio oscillator. */
    enum class Waveform
    {
        Sine,
        Triangle,
        Square,
    };

    //==========================================================================
    /**
        An ideal voltage source between two nodes: a battery, a regulated
        supply rail, a bias reference.

        The one component that does not fit the nodal formulation. Everything
        else answers "what current flows given the voltages?", which is what a
        row of G·V = I asks; a source fixes a voltage and lets the circuit decide
        the current, so there is no conductance to stamp.

        The standard fix, and where "modified" nodal analysis gets its name, is
        to make the branch current an unknown of its own. The system grows by a
        row and a column per source: the column carries the current into the two
        node equations, and the row states the constraint,

            V(positive) - V(negative) = volts

        which is why Circuit's matrix is bigger than its node count once sources
        are involved, and why `current` below is handed back rather than set.

        A grounded supply could instead have its node declared known and
        eliminated, as ground and the input are. Not done here: the saving is one
        row, and it would not generalise to a source floating between two nodes.
    */
    struct VoltageSource
    {
        NodeIndex positive, negative;

        /** The DC part, in volts. */
        double volts;

        //======================================================================
        // The varying part, if any, added on top: a mains transformer secondary
        // (the only thing a rectifier has to work with) or an LFO.

        /** Peak volts, not RMS. Zero for a plain supply, which then never
            looks at anything below. */
        double amplitude = 0.0;

        /** In hz. Only read through turnsPerSample. */
        double frequency = 0.0;

        Waveform waveform = Waveform::Sine;

        /** Where in its cycle the wave starts, in turns (0 to 1), and where the
            bias point is solved: the operating point is the circuit at its
            first sample, so the first sample follows on from it with no step.
            An LFO starts at 0; a mains winding at a quarter turn, its peak, so
            the reservoir capacitor starts charged rather than spending the
            first tenth of a second getting there. */
        double startTurn = 0.0;

        /** Where the wave is now, in turns, in [0, 1). Counted in turns rather
            than radians so the wrap is one exact subtraction and the triangle
            and square need no division. */
        double turn = 0.0;

        /** How far the wave moves a sample: frequency times the timestep, less
            any whole turns, since sampled a wave above the rate is exactly its
            alias. Worked out when the rate or the frequency is set, never per
            sample; zero for a plain supply. */
        double turnsPerSample = 0.0;

        /** The source's voltage at a point in its cycle. */
        double voltageAt(double atTurn) const noexcept
        {
            if (amplitude == 0.0)
                return volts;

            switch (waveform)
            {
                case Waveform::Triangle:
                    // 0 at the start, +1 a quarter turn in, -1 at three quarters.
                    return volts + amplitude * (atTurn < 0.25   ? 4.0 * atTurn
                                                : atTurn < 0.75 ? 2.0 - 4.0 * atTurn
                                                                : 4.0 * atTurn - 4.0);

                case Waveform::Square:
                    return volts + (atTurn < 0.5 ? amplitude : -amplitude);

                case Waveform::Sine:
                    break;
            }

            return volts + amplitude * std::sin(2.0 * std::numbers::pi * atTurn);
        }

        /** The solved branch current, in amps, flowing into the positive
            terminal -- the same sign convention SPICE reports for a source, so
            a supply powering a circuit shows a negative current. Written by
            Circuit on every sample; useful for metering current draw. */
        double current = 0.0;
    };
} // namespace CircuitComponents
