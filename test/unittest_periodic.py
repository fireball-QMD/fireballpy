import os
import unittest
import json
from os.path import join, split
from numpy.testing import assert_allclose

from ase import Atoms
from ase.io import read
from fireballpy import Fireball
from fireballpy.options import ChargesMethod


FDATA = os.environ.get('FIREBALLPY_TEST_FDATA')


@unittest.skipIf(FDATA is None, 'set FIREBALLPY_TEST_FDATA to the FData used by generate_tests.py')
class Test(unittest.TestCase):
    TOL = 1e-8
    FILENAME = 'periodic.xyz'
    DATAFILE = 'periodic.json'
    KPTS = (4,4,4)

    def setUp(self):
        self.atoms = read(join(split(__file__)[0], self.FILENAME))
        with open(join(split(__file__)[0], self.DATAFILE), 'r', encoding='utf-8') as fp:
            self.data = json.load(fp)

    def check(self, cm):
        assert isinstance(self.atoms, Atoms)
        data = self.data[cm]
        self.atoms.calc = Fireball(fdata=FDATA, kpts=self.KPTS, lazy=False,
                                   charges_method=ChargesMethod[cm.upper()], correction=False)

        self.assertAlmostEqual(self.atoms.get_potential_energy(), data['potential_energy'], delta=self.TOL)
        assert_allclose(self.atoms.get_charges(), data['partial_charges'], atol=self.TOL)
        assert_allclose(self.atoms.calc.get_shell_charges(), data['shell_charges'], atol=self.TOL)
        assert_allclose(self.atoms.calc.get_eigenvalues(), data['eigenvalues'], atol=self.TOL)
        assert_allclose(self.atoms.get_forces(), data['forces'], atol=self.TOL)

    def test_lowdin(self):
        self.check('lowdin')

    def test_weighted_lowdin(self):
        self.check('weighted_lowdin')

    def test_mulliken(self):
        self.check('mulliken')

    def test_mulliken_dipole(self):
        self.check('mulliken_dipole')

    def test_mulliken_dipole_preserving(self):
        self.check('mulliken_dipole_preserving')


if __name__ == '__main__':
    unittest.main()
