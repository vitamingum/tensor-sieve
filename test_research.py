"""Exact algebra checks independent of the GPU and of wall-clock speeds."""
from fractions import Fraction
from itertools import product, permutations
from math import gcd, prod
import unittest

from score import audit, certified_factors, lucas_lehmer, prime, score_ratio, split_two
from screen import Grid, D, BABIES, ROWS, prefilter, prp, trial
from tools.metal_bench import read_timing
from verify import P, RESULTS, lucas_mod, rows


def determinant(a):
    """Tiny independent Leibniz determinant for the circulant fixtures."""
    result = 0
    for perm in permutations(range(len(a))):
        inversions = sum(i > j for k, i in enumerate(perm) for j in perm[k+1:])
        result += (-1)**inversions * prod(row[j] for row, j in zip(a, perm))
    return result


class ResearchTests(unittest.TestCase):
    def test_exact_score(self):
        data = list(audit())
        self.assertEqual(len(data), 30)
        self.assertEqual(sum(row[-1] for row in data), 11)
        self.assertEqual(score_ratio([23, 89], 11), Fraction(2047, 1701))
        self.assertEqual(score_ratio([3, 3, 5]), Fraction(3, 1))
        self.assertEqual(split_two(45, Fraction(3)), (5, 9))
        for p, factors in certified_factors():
            if len(factors) == 2:
                self.assertEqual(split_two(2**p-1, score_ratio(factors)), tuple(sorted(factors)))
        # Binary64 loses the margin on the last prime. The exact ratio retains it.
        last = score_ratio([2**127-1])
        self.assertEqual(float(last), 2.0)
        self.assertLess(last, 2)

    def test_mixed_triangular_projection(self):
        # Upper, lower, upper. No leg is an untransformed identity.
        matrices = ([[2, 3], [0, 7]], [[3, 0], [5, 2]], [[1, -1], [0, 5]])
        t = {idx: sum(prod(a[r][i] for a, r in zip(matrices, idx)) for i in range(2))
             for idx in product(range(2), repeat=3)}
        for weight in (1, 2, 3):
            words = [w for w in product(range(2), repeat=4) if sum(w) == weight]
            for a, b, c in product(words, repeat=3):
                entry = prod(t[key] for key in zip(a, b, c))
                target = (6**(4-weight) * 70**weight) if a == b == c else 0
                self.assertEqual(entry, target)
        self.assertGreaterEqual(sum(v*v for v in t.values()), 2*6*70)

    def test_circulants(self):
        for p in (3, 5, 7):
            for coeff in ([2, -1], [-1, -1, 1]):
                f = list(coeff) + [0]*(p-len(coeff))
                a = [[f[(i-j) % p] for j in range(p)] for i in range(p)]
                n = 2**p-1
                self.assertEqual(determinant(a), n if coeff[0] == 2 else -lucas_mod(p, n))

    def test_global_fourier(self):
        # Uses the composite ring itself, with both a prime and a composite control.
        for p in (3, 5, 7, 11, 13, 23, 29, 179):
            n = 2**p-1
            self.assertTrue(all(gcd(2**j-1, n) == 1 for j in range(1, p)))
            self.assertTrue(all(gcd(2**j-2, n) == 1 for j in range(p) if j != 1))
            # Check Fourier inversion and the cyclic convolution on nontrivial inputs.
            x = [(j*j+7) % 23 for j in range(p)]
            y = [(5*j+2) % 17 for j in range(p)]
            def transform(v, sign):
                return [sum(z*(1 << ((sign*i*j) % p)) for j, z in enumerate(v)) % n
                        for i in range(p)]
            h = [a*b % n for a,b in zip(transform(x, 1), transform(y, 1))]
            result = [v * pow(p,-1,n) % n for v in transform(h, -1)]
            direct = [sum(a*y[(k-j) % p] for j, a in enumerate(x)) % n for k in range(p)]
            self.assertEqual(result, direct)
            self.assertEqual(prod((1 << (2*j % p)) - (1 << j) - 1 for j in range(p)) % n,
                             -lucas_mod(p, n) % n)

    def test_local_fourier_lifts(self):
        for p, factors in certified_factors():
            for q in set(factors):
                modulus = q**3
                # Newton lift of the simple root 2 modulo q to a p-th root modulo q^3.
                z = 2
                for _ in range(2):
                    z = (z - (pow(z,p,modulus)-1)*pow(p*pow(z,p-1,modulus),-1,modulus)) % modulus
                self.assertEqual(pow(z,p,modulus), 1)
                self.assertEqual(gcd(z-2,modulus), q**factors.count(q))
                self.assertEqual([i for i in range(p) if pow(z,i,q) == 2], [1])

    def test_grid(self):
        for p in (11, 29, 61, 179):
            n = 2**p-1
            for degree in (2,4,6):
                grid = Grid(3, n, degree)
                for k in range(1,3*ROWS+1):
                    self.assertEqual(grid.advance(), pow(3,(k*D)**degree,n))
                g = Grid(3, n, degree).probe(ROWS)
                hits = [gcd(pow(3,(k*D)**degree-j**degree,n)-1,n)
                        for k in range(1,ROWS+1) for j in BABIES]
                self.assertEqual(bool(g), any(1 < h < n for h in hits))
        self.assertEqual(Grid(1, 31, 2).probe(ROWS), 0)

    def test_screen_controls(self):
        self.assertEqual(trial(P, 2*P*100+1), 18_900_000_127)
        self.assertTrue(prime(P) and prime(18_900_000_127))
        for p in range(3, 128, 2):
            if prime(p):
                n = 2**p-1
                self.assertEqual(prp(p,n), pow(3,n-1,n) == 1)
                if lucas_lehmer(p):
                    self.assertEqual(prefilter(p,n)[0], 'survived')
        passed = [int(r['p']) for r in rows('screen.csv') if r['prp_pass']=='True']
        self.assertEqual(passed, [127,521,607,1279,2203,2281,3217])
        self.assertTrue(all(map(lucas_lehmer,passed)))

    def test_log_rejection(self):
        log = (RESULTS/'validation/1-default.log').read_text()
        self.assertGreater(read_timing(log), 0)
        for altered in (log.replace('ab2b9855', 'aaaaaaaa'), log.replace('2000', '1000'),
                        log + '\nEE\n', log + '\nWarning: FFT too small\n'):
            with self.assertRaises(ValueError):
                read_timing(altered)


if __name__ == '__main__':
    unittest.main()
