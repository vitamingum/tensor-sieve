// Exact Lucas-Lehmer. Compare GMP division with end-around carry reduction.
#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <string>

using Clock = std::chrono::steady_clock;

template<bool fold>
mpz_class lucas_lehmer(unsigned long p) {
    const mpz_class n = (mpz_class(1) << p) - 1;
    mpz_class s = 4, t, hi;
    for (unsigned long k = 0; k < p - 2; ++k) {
        t = s*s;
        if constexpr (fold) {
            // 0 <= t < n^2, so (t mod 2^p) + floor(t/2^p) < 2n.
            mpz_fdiv_q_2exp(hi.get_mpz_t(), t.get_mpz_t(), p);
            mpz_fdiv_r_2exp(s.get_mpz_t(), t.get_mpz_t(), p);
            s += hi;
            s -= 2;
            if (s < 0) s += n;
            else if (s >= n) s -= n;
        } else {
            t -= 2;
            mpz_mod(s.get_mpz_t(), t.get_mpz_t(), n.get_mpz_t());
        }
    }
    return s;
}

int main() {
    // Include a prime and a composite at similar sizes. Neither skips any step.
    std::cout << "p,repeat,reduction,seconds,zero_residue\n";
    for (unsigned long p : {19937UL, 19949UL}) {
        mpz_class reference = -1;
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 2; ++j) {
                const bool fold = (i+j) % 2;
                const auto start = Clock::now();
                const auto r = fold ? lucas_lehmer<true>(p) : lucas_lehmer<false>(p);
                const double elapsed = std::chrono::duration<double>(Clock::now()-start).count();
                if (reference == -1) reference = r;
                if (r != reference || (r == 0) != (p == 19937)) {
                    std::cerr << "Unexpected LL residue at p=" << p << '\n';
                    return 1;
                }
                std::cout << p << ',' << i+1 << ',' << (fold ? "fold" : "division")
                          << ',' << elapsed << ',' << (r == 0) << '\n';
            }
        }
    }
}
