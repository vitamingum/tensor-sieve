// det(S^2-S-I) = -L_p for odd p, S the cyclic shift. No factor inputs.
// A hit is verified by an independent modular exponentiation.
#include <gmpxx.h>
#include <chrono>
#include <iostream>
#include <stdexcept>
#include <string>

using Clock = std::chrono::steady_clock;

bool prime(unsigned long n) {
    if (n < 2) return false;
    for (unsigned long k = 2; k <= n/k; ++k)
        if (n % k == 0) return false;
    return true;
}

void probe(unsigned long p, bool hits_only) {
    const auto start = Clock::now();
    mpz_class n = (mpz_class(1) << p) - 1;
    mpz_class lucas, g;
    mpz_lucnum_ui(lucas.get_mpz_t(), p);
    const auto mid = Clock::now();
    mpz_gcd(g.get_mpz_t(), lucas.get_mpz_t(), n.get_mpz_t());
    const auto end = Clock::now();
    if (g > 1) {
        mpz_class r = 2;
        mpz_powm_ui(r.get_mpz_t(), r.get_mpz_t(), p, g.get_mpz_t());
        if (g >= n || r != 1) throw std::runtime_error("Invalid factor");
    } else if (hits_only) return;
    std::cout << p << ',' << g << ',' << (g > 1 ? "composite" : "inconclusive")
              << ',' << std::chrono::duration<double>(mid-start).count()
              << ',' << std::chrono::duration<double>(end-mid).count() << '\n';
}

int main(int argc, char **argv) {
    if (argc != 2) {
        std::cerr << "Usage: lucas_screen <odd prime exponent | --scan>\n";
        return 2;
    }
    const std::string arg = argv[1];
    std::cout << "p,gcd,status,setup_and_lucas_s,gcd_s\n";
    if (arg == "--scan") {
        for (unsigned long p=3; p<=100000; p+=2)
            if (prime(p)) probe(p, true);
    } else {
        if (arg.empty() || arg.size() > 9 || arg.find_first_not_of("0123456789") != std::string::npos)
            return 2;
        const unsigned long p = std::stoul(arg);
        if (p < 3 || !prime(p)) {
            std::cerr << "Expected an odd prime exponent\n";
            return 2;
        }
        probe(p, false);
    }
}
