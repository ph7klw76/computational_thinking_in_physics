"""Independent analytical and convergence checks. Run python tmd/test_bridge.py."""
import unittest
import numpy as np
from bridge import (MASS, STIFFNESS, DAMPING, OMEGA, GRID, FORCE,
                    matrices, modes, response, peak, simulate, optimise)


class BridgeChecks(unittest.TestCase):
    def test_modes(self):
        np.testing.assert_allclose(modes(0), [2])
        for r in np.arange(1,11)/100:
            # Closed roots of the tuned undamped characteristic polynomial.
            split = np.sqrt(r*r + 4*r)
            expected = 2*np.sqrt((2+r+np.array([-split, split]))/2)
            np.testing.assert_allclose(modes(r), expected, rtol=1e-12)
            for matrix in matrices(r):
                np.testing.assert_allclose(matrix, matrix.T)
                self.assertTrue(np.all(np.linalg.eigvalsh(matrix) > 0))

    def test_compliance(self):
        self.assertEqual(len(GRID), 601)
        w = 2*np.pi*GRID
        bare = STIFFNESS - MASS*w*w + 1j*DAMPING*w
        np.testing.assert_allclose(response(GRID,0)[:,0], 1/bare)
        # Eliminate the secondary coordinate before solving for the deck.
        for r, q, z in [(.05,1,.1), (.03,.93,.18), (.1,1.1,.06)]:
            link = r*MASS*((q*OMEGA)**2 + 2j*z*q*OMEGA*w)
            absorbed = link*r*MASS*w*w/(link-r*MASS*w*w)
            np.testing.assert_allclose(response(GRID,r,q,z)[:,0],1/(bare-absorbed),rtol=1e-11)
            np.testing.assert_allclose(response(0,r,q,z),[1/STIFFNESS]*2)
        np.testing.assert_allclose(peak(), [1.795,2.34167396e-6],rtol=1e-8)

    def test_forced_motion(self):
        t,a,rms = simulate()
        self.assertAlmostEqual(a[0],FORCE/MASS)
        self.assertEqual(t[-1],60)
        self.assertAlmostEqual(rms,simulate(rate=400)[2],places=7)
        phasor = -OMEGA**2*FORCE*response(2)[0]
        self.assertAlmostEqual(rms,abs(phasor)/np.sqrt(2),places=6)
        mask = t>=40
        np.testing.assert_allclose(a[mask],(phasor*np.exp(1j*OMEGA*t[mask])).real,atol=1e-6)

    def test_design_tradeoff(self):
        q,z = optimise()
        grid = np.linspace(.5,3.5,6001)
        self.assertLess(peak(.05,q,z,grid)[1],peak(grid=grid)[1])
        self.assertGreater(abs(response(2,.05,q,z)[0]),abs(response(2)[0]))

    def test_invalid_inputs(self):
        for parameters in [(-.1,1,.1),(.05,0,.1),(.05,1,-.1),(.05,np.nan,.2)]:
            with self.assertRaises(ValueError):
                matrices(*parameters)


if __name__ == "__main__":
    unittest.main()
