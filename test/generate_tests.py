import json
import os
from os.path import split, join
from ase import Atoms
from ase.io import read
from fireballpy import Fireball
from fireballpy.options import ChargesMethod


FDATA = os.environ['FIREBALLPY_TEST_FDATA']
CHARGES_METHOD = ['lowdin', 'weighted_lowdin', 'mulliken',
                  'mulliken_dipole', 'mulliken_dipole_preserving']


def generate_test(filename: str, kpts: tuple[int, int, int]) -> dict[str, dict[str, float | list[float]]]:
    xyz = join(split(__file__)[0], filename)
    atoms = read(xyz)
    assert isinstance(atoms, Atoms)

    results = {}
    for cm in CHARGES_METHOD:
        print(cm)
        atoms.calc = Fireball(fdata=FDATA, kpts=kpts, lazy=False,
                              charges_method=ChargesMethod[cm.upper()],
                              correction=False, verbose=True)

        results[cm] = {}
        results[cm]['potential_energy'] = float(atoms.get_potential_energy())
        results[cm]['partial_charges'] = atoms.get_charges().tolist()
        results[cm]['shell_charges'] = atoms.calc.get_shell_charges().tolist()
        results[cm]['eigenvalues'] = atoms.calc.get_eigenvalues().tolist()
        results[cm]['forces'] = atoms.get_forces().tolist()
    return results


def save_test(filename: str, results: dict[str, dict[str, float | list[float]]]) -> None:
    with open(join(split(__file__)[0], filename), 'w', encoding='utf-8') as fp:
        json.dump(results, fp, ensure_ascii=False, indent=4)


if __name__ == '__main__':
    resmolecule = generate_test('molecule.xyz', kpts=(1,1,1))
    save_test('molecule.json', resmolecule)

    resperiodic = generate_test('periodic.xyz', kpts=(4,4,4))
    save_test('periodic.json', resperiodic)
