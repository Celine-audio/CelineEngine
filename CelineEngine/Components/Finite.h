#pragma once

#include <bit>
#include <cstdint>

//==============================================================================
/**
    Finiteness tests that survive fast math.

    Céline compiles Windows Release with fast math (`/fp:fast` under clang-cl),
    which promises the compiler that no float is ever NaN or infinite, and the
    compiler takes the promise literally: `std::isfinite(x)` folds to `true` and
    `std::isnan(x)` to `false`, so a guard written with them is deleted from the
    shipped plugin and passes NaN straight through, while the same guard works
    in Debug. `-Wnan-infinity-disabled` there is the compiler saying so. macOS
    and Linux are built without fast math, but a guard must not depend on the
    flags of whoever compiles it, and these hold under any of them.

    Testing the exponent bits instead is not enough on its own. Clang marks float
    arguments and the results of fast-math arithmetic `nofpclass(nan inf)`, and
    InstCombine recognises `(bits & exponentMask) == exponentMask` as a class test
    on the float it came from, which it then folds with that knowledge: measured
    on Apple clang 21, a `std::bit_cast` test was gone at -Ofast just as
    `std::isfinite` was. So the bits go through an empty `asm` statement first,
    which the optimiser has to treat as producing an integer it knows nothing
    about. It emits no instruction; the cost is moving the value to an integer
    register (one `fmov` on arm64), which is why these are kept to the guards at
    the edges of a sample rather than used in the Newton loop's arithmetic.

    Plain MSVC has no GNU `asm`; there the bits pass through a `volatile`, which
    no compiler may see through either.
*/
namespace CircuitComponents
{
    namespace Finite
    {
        namespace Detail
        {
            template <typename Bits>
            inline Bits opaque(Bits bits) noexcept
            {
               #if defined(__GNUC__) || defined(__clang__)
                __asm__("" : "+r"(bits));
                return bits;
               #else
                volatile Bits hidden = bits;
                return hidden;
               #endif
            }
        }

        /** Infinity and a quiet NaN, from their bit patterns. Identical to
            std::numeric_limits' outside fast math; inside it, those are what
            `-Wnan-infinity-disabled` reports, and for a value only ever returned,
            never computed with, these say the same thing without the warning. */
        inline constexpr double infinity = std::bit_cast<double>(0x7ff0000000000000ull);
        inline constexpr double quietNaN = std::bit_cast<double>(0x7ff8000000000000ull);

        /** True unless x is NaN or ±infinity, whatever the floating-point flags. */
        inline bool isFinite(float x) noexcept
        {
            constexpr std::uint32_t exponent = 0x7f800000u;
            return (Detail::opaque(std::bit_cast<std::uint32_t>(x)) & exponent) != exponent;
        }

        /** True unless x is NaN or ±infinity, whatever the floating-point flags. */
        inline bool isFinite(double x) noexcept
        {
            constexpr std::uint64_t exponent = 0x7ff0000000000000ull;
            return (Detail::opaque(std::bit_cast<std::uint64_t>(x)) & exponent) != exponent;
        }

        /** True only if x is NaN, whatever the floating-point flags. */
        inline bool isNaN(double x) noexcept
        {
            constexpr std::uint64_t exponent = 0x7ff0000000000000ull;
            constexpr std::uint64_t mantissa = 0x000fffffffffffffull;
            const auto bits = Detail::opaque(std::bit_cast<std::uint64_t>(x));
            return (bits & exponent) == exponent && (bits & mantissa) != 0;
        }
    }
}
