#pragma once

#include <algorithm>
#include <cmath>
#include <vector>

#if ! defined(CELINE_RESTRICT)
    #if defined(_MSC_VER)
        #define CELINE_RESTRICT __restrict
    #elif defined(__GNUC__) || defined(__clang__)
        #define CELINE_RESTRICT __restrict__
    #else
        #define CELINE_RESTRICT
    #endif
#endif

namespace CelineEngine
{
    //==========================================================================
    /**
        A small dense LU solver with partial pivoting, sized once and then
        reused forever without allocating.

        Circuit solves G·V = I every sample, and once per Newton iteration when
        nonlinear devices are involved. All storage is allocated in resize(),
        from Circuit::prepare() on the message thread; every method afterwards is
        allocation-free.

        Two phases, so the linear case skips most of the work:

            std::copy (stampedMatrix, ..., solver.data());
            solver.factorise();      // O(n^3), only when values change
            solver.solveInPlace (b); // O(n^2) a right-hand side

        Circuit solves through the factorisation only when the system changes
        (the DK matrices, and the per-term columns of
        Circuit::precomputeLinearTermColumns()); per sample it reads those, and
        solves Newton systems with eliminateAndSolve().

        Double precision on purpose: a circuit mixes conductances over many
        orders of magnitude -- gmin at 1e-12 S, a 1M resistor at 1e-6 S, a
        conducting diode at ~1e-1 S -- and float's seven digits are not enough
        headroom once diodes are in the matrix. Only the solve is double; the
        audio in and out stays float.

        Header-only: eliminateAndSolve() runs once per Newton iteration on a
        small system -- a 6 x 6 on a three-valve preamp -- and out of line it
        paid a call and could not unroll for the size it was given. Together with
        the valve models' reciprocals, that measured 2-5% on the valve sheets.
    */
    class DenseSolver
    {
       public:
        /** Allocates for an n x n system. Call from prepare(), never from the audio thread. */
        void resize(int n)
        {
            dimension = n;
            matrix.assign(static_cast<size_t>(n * n), 0.0);
            rowSwaps.assign(static_cast<size_t>(n), 0);
            invDiagonal.assign(static_cast<size_t>(n), 0.0);
            transposed.assign(static_cast<size_t>(n * n), 0.0);
        }

        int size() const noexcept { return dimension; }

        /** Raw matrix storage. Callers stamp a full system elsewhere and bulk-copy
            it in, which is why there's no element accessor here: every caller
            already has its own matrix to build, and a second stamping path would
            be one more thing to keep in step. */
        double* data() noexcept { return matrix.data(); }
        const double* data() const noexcept { return matrix.data(); }

        /** In-place LU decomposition with partial pivoting.
            Returns false if the matrix is singular, in which case the stored
            factorisation must not be used. */
        bool factorise() noexcept { return factorise(dimension); }

        /** In-place LU decomposition of an n x n system stored row-major with stride n
            at the start of matrix (n <= dimension). Zero allocations. */
        bool factorise(int n) noexcept
        {
            double* a = matrix.data();

            for (int k = 0; k < n; ++k)
            {
                // Partial pivoting: swap in the row with the largest element in this column.
                const int pivotRow = pivotRowFor(a, n, k);
                rowSwaps[static_cast<size_t>(k)] = pivotRow;

                if (pivotRow != k)
                    std::swap_ranges(a + k * n, a + k * n + n, a + pivotRow * n);

                const double pivot = a[k * n + k];

                // A well-formed netlist can't produce a singular matrix (the companion
                // models give every reactive branch a finite conductance, and gmin
                // backstops the nonlinear ones), so this means something is wrong with
                // the netlist rather than with the numerics.
                if (std::abs(pivot) < singularPivot)
                    return false;

                // Kept for the back substitution, which would otherwise divide by
                // this same pivot on every solve. The factorisation needs the
                // reciprocal anyway, so storing it makes the divides in solveInPlace
                // free rather than merely cheaper.
                const double invPivot = 1.0 / pivot;
                invDiagonal[static_cast<size_t>(k)] = invPivot;

                const double* const CELINE_RESTRICT pivotRowData = a + k * n;

                for (int row = k + 1; row < n; ++row)
                {
                    double* const CELINE_RESTRICT target = a + row * n;
                    const double factor = target[k] * invPivot;
                    target[k] = factor; // stored as the L factor

                    if (factor != 0.0)
                        for (int col = k + 1; col < n; ++col)
                            target[col] -= factor * pivotRowData[col];
                }
            }

            // The substitutions below walk the factors a column at a time, so they
            // want each column contiguous. Copied once here rather than built up
            // during the elimination, because a later pivot swaps whole rows --
            // the L entries already written included -- and only the finished
            // factorisation says where everything ended up. O(n^2) against the
            // elimination's O(n^3).
            double* t = transposed.data();

            for (int row = 0; row < n; ++row)
            {
                const double* source = a + row * n;

                for (int col = 0; col < n; ++col)
                    t[col * n + row] = source[col];
            }

            return true;
        }

        /** Solves for the right-hand side using the factorisation from the last
            successful factorise() call. `rhs` (n elements) is overwritten with
            the solution. */
        void solveInPlace(double* CELINE_RESTRICT rhs) const noexcept { solveInPlace(rhs, dimension); }

        /** Solves an n x n system using the factorisation from factorise(n). */
        void solveInPlace(double* CELINE_RESTRICT rhs, int n) const noexcept
        {
            const double* const CELINE_RESTRICT t = transposed.data();
            const double* const CELINE_RESTRICT inv = invDiagonal.data();

            // Apply the same row swaps the factorisation made.
            for (int k = 0; k < n; ++k)
            {
                const int pivotRow = rowSwaps[static_cast<size_t>(k)];
                if (pivotRow != k)
                    std::swap(rhs[k], rhs[pivotRow]);
            }

            // Both substitutions go a column at a time: once an unknown is known,
            // its contribution is taken off every row still waiting on it. Written
            // a row at a time instead -- a dot product per row -- every
            // multiply-add waits on the one before it, and on a 19-port sheet that
            // chain made this the single most expensive function in the engine.
            // Column by column, the rows are independent and the inner loop
            // vectorises, which is what the transposed copy is for.
            //
            // The forward pass subtracts in the same order as the row form did, so
            // it is bit-identical to it. The back pass cannot be: its unknowns
            // emerge last-first, so each row's terms are now taken off in the
            // opposite order -- a difference in the last bits of a double, far
            // below the Newton tolerance this feeds.

            // Forward substitution (L has an implicit unit diagonal).
            for (int col = 0; col < n - 1; ++col)
            {
                const double x = rhs[col];
                if (x == 0.0)
                    continue;

                const double* const CELINE_RESTRICT column = t + col * n + col + 1;
                double* const CELINE_RESTRICT target = rhs + col + 1;
                const int count = n - 1 - col;

                for (int row = 0; row < count; ++row)
                    target[row] -= column[row] * x;
            }

            // Back substitution. Multiplying by the stored reciprocal rather than
            // dividing by the diagonal costs up to an ulp against a correctly
            // rounded divide -- immaterial next to a solver whose convergence
            // tolerance is 1e-4 and whose result is rounded to float -- and saves n
            // divides on every solve, which for a linear circuit is every sample.
            for (int col = n - 1; col >= 0; --col)
            {
                const double x = rhs[col] * inv[col];
                rhs[col] = x;
                if (x == 0.0)
                    continue;

                const double* const CELINE_RESTRICT column = t + col * n;

                for (int row = 0; row < col; ++row)
                    rhs[row] -= column[row] * x;
            }
        }

        /** Factorises and solves in one pass, for a matrix that is used for a
            single solve and then rebuilt -- a Newton iteration's Jacobian.

            The right-hand side rides along with the elimination, so the forward
            substitution happens inside the row operations rather than after
            them, and none of what solveInPlace() needs for later solves is
            built. Which is also why solveInPlace() must not be called after
            this: the factorisation it would use is not there.

            `rhs` (n elements) is overwritten with the solution. Returns false
            if the matrix is singular. */
        bool factoriseAndSolve(double* rhs) noexcept
        {
            // 1/U(k,k) goes onto a's own diagonal rather than into invDiagonal.
            // Nothing here keeps a factorisation, so the diagonal it would
            // overwrite is dead the moment the back substitution has read it --
            // and taking the invDiagonal == nullptr path is what lets
            // eliminateAndSolve() pick eliminate<N>() for the small sizes,
            // where the loops unroll and the whole elimination stays in
            // registers. Same arithmetic in the same order either way: the same
            // answers to the bit where the build rounds as written (Debug), and
            // to rounding under Release's fast math, which may fold a pivot's
            // reciprocal differently in the two instantiations. "The Newton
            // elimination is the same whichever way it keeps its pivots" in
            // Céline's tests/CelineEngine.cpp holds it to that.
            return eliminateAndSolve(matrix.data(), rhs, dimension);
        }

        /** Solves the n x n row-major system a x = rhs in place by Gaussian
            elimination with partial pivoting, rhs becoming x and a destroyed.
            1/U(k,k) goes into `invDiagonal` when given, otherwise onto a's own
            diagonal, which needs no storage of its own -- for a system whose size
            changes from call to call, where a sized DenseSolver would allocate.

            The one statement of the elimination: factoriseAndSolve() and the
            reduced Newton step both call it, and a test holds them to the bit.
            False if a pivot vanishes. */
        static bool eliminateAndSolve(double* CELINE_RESTRICT a, double* CELINE_RESTRICT rhs, int n,
                                      double* CELINE_RESTRICT invDiagonal = nullptr) noexcept
        {
            // A Newton system is three to twelve rows on every circuit that has
            // one, solved once per iteration. With its size known at compile time
            // the loops unroll and the whole elimination stays in registers, so
            // the small sizes get their own instance of the same template: the
            // reduced Newton step's systems, which keep 1/U(k,k) on a's diagonal.
            if (invDiagonal == nullptr)
            {
                switch (n)
                {
                    case 1: return eliminate<1, true>(a, rhs, n, nullptr);
                    case 2: return eliminate<2, true>(a, rhs, n, nullptr);
                    case 3: return eliminate<3, true>(a, rhs, n, nullptr);
                    case 4: return eliminate<4, true>(a, rhs, n, nullptr);
                    case 5: return eliminate<5, true>(a, rhs, n, nullptr);
                    case 6: return eliminate<6, true>(a, rhs, n, nullptr);
                    case 7: return eliminate<7, true>(a, rhs, n, nullptr);
                    case 8: return eliminate<8, true>(a, rhs, n, nullptr);
                    default: return eliminate<0, true>(a, rhs, n, nullptr);
                }
            }

            return eliminate<0, false>(a, rhs, n, invDiagonal);
        }

       private:
        /** eliminateAndSolve()'s elimination: factorise()'s, pivot for pivot, with
            the right-hand side swapped and reduced alongside each row. 1/U(k,k)
            goes onto a's diagonal when `SelfDiag` is true, or into `inv[k]`
            otherwise. `Fixed` is the size when it is known at compile time, 0
            when it is `n`; either way the arithmetic and its order are the same,
            so the answers are too. */
        template <int Fixed, bool SelfDiag>
        static bool eliminate(double* CELINE_RESTRICT a, double* CELINE_RESTRICT rhs, int n,
                              double* CELINE_RESTRICT inv) noexcept
        {
            const int size = Fixed > 0 ? Fixed : n;

            for (int k = 0; k < size; ++k)
            {
                const int pivotRow = pivotRowFor(a, size, k);
                double* const pivotRowBase = a + k * size;

                if (pivotRow != k)
                {
                    std::swap_ranges(pivotRowBase + k, pivotRowBase + size, a + pivotRow * size + k);
                    std::swap(rhs[k], rhs[pivotRow]);
                }

                const double pivot = pivotRowBase[k];

                if (std::abs(pivot) < singularPivot)
                    return false;

                const double invPivot = 1.0 / pivot;
                if constexpr (SelfDiag)
                    pivotRowBase[k] = invPivot;
                else
                    inv[k] = invPivot;

                const double* const CELINE_RESTRICT pivotRowData = pivotRowBase;
                const double rhsK = rhs[k];

                for (int row = k + 1; row < size; ++row)
                {
                    double* const CELINE_RESTRICT target = a + row * size;
                    const double factor = target[k] * invPivot;

                    if (factor != 0.0)
                    {
                        for (int col = k + 1; col < size; ++col)
                            target[col] -= factor * pivotRowData[col];

                        rhs[row] -= factor * rhsK;
                    }
                }
            }

            // Back substitution a column at a time, as in solveInPlace(), though
            // here the column is strided: copying U out to make it contiguous would
            // cost as much as the substitution it speeds up. Each row is still
            // independent of the others, which is what matters.
            for (int col = size - 1; col >= 0; --col)
            {
                const double invDiag = SelfDiag ? a[col * size + col] : inv[col];
                const double x = rhs[col] * invDiag;
                rhs[col] = x;

                if (x == 0.0)
                    continue;

                for (int row = 0; row < col; ++row)
                    rhs[row] -= a[row * size + col] * x;
            }

            return true;
        }

        /** The row at or below k with the largest entry in column k. */
        static int pivotRowFor(const double* a, int n, int k) noexcept
        {
            int pivotRow = k;
            double maxAbs = std::abs(a[k * n + k]);

            for (int row = k + 1; row < n; ++row)
            {
                const double v = std::abs(a[row * n + k]);

                if (v > maxAbs)
                {
                    maxAbs = v;
                    pivotRow = row;
                }
            }

            return pivotRow;
        }

        /** A pivot smaller than this means the matrix is singular. */
        static constexpr double singularPivot = 1.0e-300;

        int dimension = 0;
        std::vector<double> matrix;      // n x n, row-major; holds L and U after factorise()
        std::vector<int> rowSwaps;       // pivot row chosen at each elimination step
        std::vector<double> invDiagonal; // 1/U(k,k), so back substitution multiplies
        std::vector<double> transposed;  // the factors again, column by column, for solveInPlace()
    };
} // namespace CelineEngine
