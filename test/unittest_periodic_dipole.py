import os
import unittest
import warnings

import numpy as np
from numpy.testing import assert_allclose

from ase import Atoms
from ase.build import molecule
from fireballpy import Fireball
from fireballpy.options import ChargesMethod, DipoleMethod


FDATA = os.environ.get('FIREBALLPY_TEST_FDATA')


def dry_ice(a0=5.624, dco=1.161):
    sites = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]])*a0
    dirs = np.array([[1, 1, 1], [-1, 1, -1], [-1, -1, 1], [1, -1, -1]])/np.sqrt(3)
    pos, sym = [], ''
    for s, d in zip(sites, dirs):
        pos += [s, s + dco*d, s - dco*d]
        sym += 'COO'
    a = Atoms(sym, positions=np.array(pos) + [0.31, 0.27, 0.23], cell=[a0]*3, pbc=True)
    a.wrap()
    return a


def water_dimer(d=8.0):
    a = molecule('H2O')
    b = molecule('H2O')
    b.rotate(70, 'x')
    b.translate([0.4, 0.3, d])
    a += b
    a.translate([0.31, 0.27, 0.23])
    return a


@unittest.skipIf(FDATA is None, 'set FIREBALLPY_TEST_FDATA to an FData path with H, C and O')
class Test(unittest.TestCase):
    TOL_E = 1e-7
    TOL_F = 1e-6

    def calc(self, charges_method='stationary_charges', **kwargs):
        return Fireball(fdata=FDATA, charges_method=ChargesMethod[charges_method.upper()],
                        dipole_method=DipoleMethod.IMPROVED, correction=False, **kwargs)

    def energy_forces(self, atoms, **kwargs):
        atoms = atoms.copy()
        atoms.calc = self.calc(**kwargs)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return atoms.get_potential_energy(), atoms.get_forces().copy()

    def test_cluster_limit(self):
        a = water_dimer()
        e0, f0 = self.energy_forces(a)
        b = a.copy()
        b.set_cell([30.0]*3)
        b.center()
        b.pbc = True
        e1, f1 = self.energy_forces(b, kpts=(1, 1, 1))
        self.assertAlmostEqual(e1, e0, delta=1e-3)
        assert_allclose(f1, f0, atol=1e-3)

    def test_translation(self):
        a = dry_ice()
        for cm in ('stationary_charges', 'weighted_lowdin'):
            e0, f0 = self.energy_forces(a, charges_method=cm, kpts=(2, 2, 2))
            b = a.copy()
            b.translate([0.43, -0.17, 0.29])
            e1, f1 = self.energy_forces(b, charges_method=cm, kpts=(2, 2, 2))
            self.assertAlmostEqual(e1, e0, delta=self.TOL_E)
            assert_allclose(f1, f0, atol=self.TOL_F)

    def test_lattice_translation(self):
        a = dry_ice()
        e0, f0 = self.energy_forces(a, kpts=(2, 2, 2))
        b = a.copy()
        b.positions[1] += 3*a.cell[0] - 2*a.cell[2]
        e1, f1 = self.energy_forces(b, kpts=(2, 2, 2))
        self.assertAlmostEqual(e1, e0, delta=self.TOL_E)
        assert_allclose(f1, f0, atol=self.TOL_F)

    def test_sum_forces(self):
        e, f = self.energy_forces(dry_ice(), kpts=(2, 2, 2))
        assert_allclose(f.sum(axis=0), 0.0, atol=self.TOL_F)

    def test_supercell(self):
        a = dry_ice()
        kpts = np.array([[0.0, 0.0, 0.0], [1/3, 0.0, 0.0], [2/3, 0.0, 0.0]])
        e0, f0 = self.energy_forces(a, kpts=kpts)
        e1, f1 = self.energy_forces(a.repeat((3, 1, 1)), kpts=(1, 1, 1))
        self.assertAlmostEqual(e1/(3*len(a)), e0/len(a), delta=1e-6)

    def test_finite_differences(self):
        a = dry_ice()
        a.rattle(0.02, seed=3)
        s = a.copy()
        s.calc = self.calc(kpts=(2, 2, 2))
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            s.get_potential_energy()
        q = s.calc.get_shell_charges()
        b = a.copy()
        b.calc = self.calc(kpts=(2, 2, 2), initial_charges=q, fix_charges=True)
        f = b.get_forces().copy()
        h = 1e-4
        for i, k in [(0, 0), (1, 1), (2, 2), (4, 0), (7, 1)]:
            e = []
            for sg in (1, -1):
                b.positions[i, k] += sg*h
                e.append(b.get_potential_energy())
                b.positions[i, k] -= sg*h
            self.assertAlmostEqual(f[i, k], -(e[0] - e[1])/(2*h), delta=1e-5)


if __name__ == '__main__':
    unittest.main()
