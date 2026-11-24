#pragma once

//==============================================================================
/** Per-phase counters for the per-sample path, off unless asked for.

    Build with CELINE_ENGINE_PROFILE defined to turn them on. Otherwise -- every
    ordinary build, and every shipping one -- CELINE_ENGINE_PROFILE_SCOPE() expands
    to nothing, so the instrumentation costs nothing at all.

    It exists because the engine's expensive parts are not the ones that look
    expensive. On a three-stage valve preamp at 48 kHz a sample was roughly:

        linearise devices        ~45%     four transcendentals a valve
        Newton step solve        ~28%     k x k assembly and elimination
        the per-sample solve     ~11%     one product of precomputed columns
        port residual             ~7%
        port voltage limiters     ~5%
        reactive state + RHS      ~9%

    So an optimisation aimed at the solver's elimination, which reads like the
    hard part, is aimed at a quarter of the time. Read the breakdown before
    choosing: "Engine diagnostics: phase breakdown" in Céline's
    tests/HeavyAmpSheets.cpp, built with the macro defined, prints it per circuit.

    A phase is timed by one line at the top of the function that is that phase:

        CELINE_ENGINE_PROFILE_SCOPE(Linearise);

    On x86 a tick is a TSC tick, which follows wall clock rather than core
    cycles, so read them as ratios. Elsewhere (Apple Silicon) there is no TSC and
    a tick is a nanosecond of the steady clock, which is coarser: read short
    phases there as averages over many calls.

    With the macro defined the counters are plain globals: profile one circuit on
    one thread at a time.
*/
#include <chrono>
#include <cstdint>

#if defined(_MSC_VER)
    #include <intrin.h>
#endif

namespace CelineEngine::Profile
{
    enum Slot
    {
        BuildRhs,
        LinearSolve,
        Limiters,
        Linearise,
        Residual,
        StepSolve,
        StepEliminate,
        FullStep,
        WriteBack,
        Reactive,
        ProcessTotal,
        SlotCount
    };

    inline const char* const slotNames[SlotCount] = {
        "build right-hand side",
        "linear solve",
        "port voltage limiters",
        "linearise devices",
        "port residual",
        "Newton step, whole",
        "  of which k x k eliminate",
        "  of which full J + factorise",
        "write back",
        "reactive state",
        "whole process()",
    };

    /** A TSC read where there is one: a fixed rate whatever the core is doing,
        which is the right clock for a benchmark, since wall time drifts with
        turbo and the effects measured here are a few per cent. Elsewhere the
        steady clock, in nanoseconds. */
    inline uint64_t now() noexcept
    {
    #if defined(_MSC_VER)
        return __rdtsc();
    #elif defined(__x86_64__)
        uint32_t lo = 0, hi = 0;
        __asm__ __volatile__("rdtsc" : "=a"(lo), "=d"(hi));
        return (static_cast<uint64_t>(hi) << 32) | lo;
    #else
        return static_cast<uint64_t>(std::chrono::duration_cast<std::chrono::nanoseconds>(
                                         std::chrono::steady_clock::now().time_since_epoch())
                                         .count());
    #endif
    }

    /** Whether the counters are taking readings (with the macro defined), and
        what they have read: ticks and calls per slot. */
    inline bool enabled = false;
    inline double ticks[SlotCount] = {};
    inline double calls[SlotCount] = {};

    inline void reset() noexcept
    {
        for (int i = 0; i < SlotCount; ++i)
        {
            ticks[i] = 0.0;
            calls[i] = 0.0;
        }
    }

    /** Adds the time from its construction to its destruction to a slot. */
    struct Timer
    {
        explicit Timer(Slot s) noexcept
            : slot(s), start(enabled ? now() : 0)
        {
        }

        ~Timer() noexcept
        {
            if (enabled)
            {
                ticks[slot] += static_cast<double>(now() - start);
                calls[slot] += 1.0;
            }
        }

        Timer(const Timer&) = delete;
        Timer& operator=(const Timer&) = delete;

        Slot slot;
        uint64_t start;
    };
} // namespace CelineEngine::Profile

#define CELINE_ENGINE_PROFILE_JOIN_(a, b) a##b
#define CELINE_ENGINE_PROFILE_JOIN(a, b) CELINE_ENGINE_PROFILE_JOIN_(a, b)

#if defined(CELINE_ENGINE_PROFILE)
    /** Times the rest of the enclosing scope into a slot. */
    #define CELINE_ENGINE_PROFILE_SCOPE(slot) \
        const ::CelineEngine::Profile::Timer CELINE_ENGINE_PROFILE_JOIN(celineProfileTimer, __LINE__)(::CelineEngine::Profile::slot)
#else
    #define CELINE_ENGINE_PROFILE_SCOPE(slot) static_cast<void>(0)
#endif
