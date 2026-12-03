from __future__ import annotations
from pathlib import Path
from typing import SupportsFloat
import time
import warnings

import numpy as np
from numpy.typing import ArrayLike, NDArray
from ase.calculators.calculator import Calculator, PropertyNotPresent, all_changes

from fireballpy.atoms import AtomSystem
from fireballpy.fdata import FDataFiles, FData
from fireballpy.kpoints import KPoints
from fireballpy.fireball import BaseFireball
from fireballpy.options import DipoleMethod

from fireballpy._fireball import set_qmmm, update_qmmm, get_qmmm_forces

_fb_owner: None | int = time.time_ns()

class Fireball(Calculator):
    """Python implementation of Fireball DFT code compatible with ASE API.

    The idea of this DFT code is to make use of precomputed integrals of
    the basis functions (called FData) and to implement self consistency
    over the point charges to gain a massive speed improvement.

    This class has been designed with the idea of being used as part of
    `ASE's API <https://wiki.fysik.dtu.dk/ase/>`_.
    As such, it needs to be attached to a valid :class:`ase.Atoms` object.
    The periodicity is taken from ``atoms.pbc``: the cell vectors along the directions
    with ``pbc=False`` are ignored, so an :class:`ase.Atoms` object with a cell and
    ``pbc=False`` is computed as a cluster.

    For a detailed tutorial on how to use this class please look at
    the :ref:`FireballPy User Guide <user_guide>`.

    Parameters
    ----------
    fdata : str | pathlib.Path | FData
        FData to be used. See ``FData.available_fdatas()``
        for a table of provided FData.
    lazy : bool, optional
        If set to ``True`` (default) it will only load necessary files for the species
        which are involved in the computation. If set to ``False`` it will load
        the FData for all the species available in it. This will add a significant overhead
        at the exchange of not having to load new species if they are added later.
    verbose : bool, optional
        If ``True`` information of the convergence of the SCF loop will be printed on screen.
        Default is ``False``.
    kpts : ArrayLike[int] | ArrayLike[float] | float, optional
        Specify the k-points for a periodic computation. It can be either a set of three
        Monkhorst-Pack indices, a nkpts x 3 array with the coordinates of the k-points
        in reciprocal cell units, or a density of k-points in inverse angstroms.
        By default, it will generate a ``(1, 1, 1)`` Monkhorst-Pack corresponding to the Gamma
        point alone.
    **kwargs
        Advanced options. May requiere previous experience with DFT computations:

        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | Property                   | Type                 | Description                                                              |
        +============================+======================+==========================================================================+
        | ``gamma``                  | ``bool`` or ``None`` | If the k-points are to be generated from a Monkhorst-Pack or from a      |
        |                            |                      | k-point density, should the Gamma (``[0, 0, 0]``) point be forcefully    |
        |                            |                      | included (``True``), forcefully excluded (``False``) or                  |
        |                            |                      | don't care whether it is included or not (``None``, default)             |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``charges_method``         | ``ChargesMethod``    | How the autoconsistency in the charges will be performed.                |
        |                            | or ``None``          | By default depends on the FData (``None``).                              |
        |                            |                      | If a custom FData is selected, then this parameter must be specified.    |
        |                            |                      | For more options see :ref:`here <charges_methods>`.                      |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``dipole_method``          | ``DipoleMethod``     | Whether to use the improved dipole description (``IMPROVED``, default)   |
        |                            |                      | or not (``LEGACY``).                                                     |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``total_charge``           | ``int``              | Total charge of the system in elementary charge units                    |
        |                            |                      | (1 extra electron will be ``total_charge = -1``). Default is 0.          |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``electronic_temperature`` | ``float``            | Temperature applied to the self-consistent loop to avoid problems        |
        |                            |                      | with the Fermi function. By default this is 100.0.                       |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``correction``             | ``dict`` or ``None`` | By default (``None``) will apply DFT-D3 correction for the selected      |
        |                            |                      | FData if optimized parameters are available                              |
        |                            |                      | (see ``available_fdatas()``).                                            |
        |                            |                      | Also, it may be a dictionary with the parameters for DFT-D3 correction   |
        |                            |                      | The dictionary must contain the keys ``'kind'`` (right now it can only   |
        |                            |                      | be ``'dftd3'``), ``'damping'`` and either ``'method'`` or                |
        |                            |                      | ``'params_tweaks'``. It may be forcefully shut down by providing         |
        |                            |                      | ``False``. For more information, see                                     |
        |                            |                      | `Simple DFT-D3 documentation <https://dftd3.readthedocs.io>`_.           |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``initial_charges``        | ``ArrayLike[float]`` | A ``(natoms, nshells)`` array with the charges of each atom shell        |
        |                            | or ``None``          | (0 if no shell for that atom is defined). Default are neutral charges.   |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``fix_charges``            | ``bool``             | If ``True`` there no self-consistent loop on the shell charges           |
        |                            |                      | will be performed. Default is ``False``.                                 |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``mixer_kws``              | ``dict``             | Dictionary with the charges mixer options. For reference                 |
        |                            |                      | see :ref:`here <mixer>`.                                                 |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``ewald_kws``              | ``dict``             | Grid options of the long-range term for periodic systems with            |
        |                            |                      | ``dipole_method = IMPROVED``. See :class:`BaseFireball`.                 |
        +----------------------------+----------------------+--------------------------------------------------------------------------+
        | ``fix_shells``             | ``FixShellsMethod``, | Shells fixed to their neutral charge by                                  |
        |                            | ``ArrayLike[int]``   | ``charges_method=STATIONARY_CHARGES``. ``AUTO``/``None`` (default):      |
        |                            | or ``None``          | shells with zero neutral charge; ``ONLYD``: only l=2 shells; ``NONE``:   |
        |                            |                      | all free; or a 0/1 mask per shell in global shell order                  |
        |                            |                      | (shells of atom 1, then atom 2, ...).                                    |
        +----------------------------+----------------------+--------------------------------------------------------------------------+

    Methods
    -------
    get_eigenvalues(kpt=0, spin=0)
        Obtain Hamiltonian eigenvalues in eV.
    get_eigenvectors(kpt=0, spin=0)
        Obtain the wavefunction coefficients.
    get_fermi_level()
        Obtain the Fermi energy in eV.
    get_ibz_k_points()
        Obtain the coordinates of k-points used in the computation.
    get_k_point_weights()
        Obtain the associated weights of the k-points.
    get_number_of_bands()
        Obtain the number of orbitals considered.
    get_number_of_shells()
        Obtain the number of shells considered.
    get_shell_charges()
        Obtain the charges of each shell.
    embed(q_p, rc=0.1, rc2=1e200, width=1.0):
        Return the point charge embeding.
    fix_charges()
        Fix shell charges
    unfix_charges()
        Unfix shell charges

    Notes
    -----
    If you use this code in a publication please cite us [Lewis2011]_.

    .. [Lewis2011] James. P. Lewis, et al.,
                   "Advances and applications in the FIREBALL ab initio
                   tight-binding molecular-dynamics formalism",
                   *Phys. Status Solidi B*, 248(9):1989-2007, 2011.
                   `DOI:10.1002/pssb.201147259
                   <https://doi.org/10.1002/pssb.201147259>`_

    """
    _valid_kwargs = {"gamma": None,
                     "charges_method": None,
                     "dipole_method": DipoleMethod.IMPROVED,
                     "total_charge": 0,
                     "electronic_temperature": 100.0,
                     "fix_charges": False,
                     "correction": None,
                     "initial_charges": None,
                     "mixer_kws": None,
                     "ewald_kws": None,
                     "fix_shells": None}

    implemented_properties = ["energy", "free_energy", "forces", "charges"]

    calc_properties = ["shell_charges", "fermi_level", "eigenvalues",
                       "ibz_kpoints", "kpoint_weights"]

    ignored_changes = set(["initial_magmoms"])

    def __init__(self, fdata: str | Path | FData, *,
                 lazy: bool = True,
                 verbose: bool = False,
                 kpts: ArrayLike | SupportsFloat = (1, 1, 1),
                 **kwargs) -> None:
        Calculator.__init__(self, **kwargs)
        self._init_time = time.time_ns()
        self.fireball: BaseFireball | None = None
        self.nspin = 1
        self.fdata = fdata
        self.lazy = lazy
        self.verbose = verbose
        self.kpts = kpts

        # Sadly for us we cannot check many things here, we have
        # to wait for the call to calculate.
        # We just check the most basic thing and pray the user is not mad about it.
        for k in kwargs:
            if k not in self._valid_kwargs:
                raise ValueError(f"Parameter '{k}' not recognised.")
        self._kwargs = {}
        for k in self._valid_kwargs:
            self._kwargs[k] = kwargs.get(k, self._valid_kwargs[k])
        self.gamma = bool(self._kwargs.pop("gamma"))
        self.isfix_charges = bool(self._kwargs.pop("fix_charges"))

    def get_eigenvalues(self, kpt=0, spin=0) -> NDArray[np.float64]:
        """Get the eigenvalues of the hamiltonian in electronvolts.

        Parameters
        ----------
        kpt : int
            Index of the k-point to obtain the eigenvalues. Check ``Fireball.get_ibz_k_points()``.
            By default takes the first (``kpt = 0``).
        spin : int
            Spin index for the eigenvalues. Currently dummy as no spin polarisation is implemented.

        Returns
        -------
        NDArray[float]
            Array with the eigenvalues for the requested k-point.

        Raises
        ------
        PropertyNotPresent
            If any computation has been done and eigenvalues were not yet computed.
        IndexError
            If the an out-of-bounds k-point index is requested.
        NotImplementedError
            If ``spin != 0`` is requested.
        """
        if self.fireball is None:
            raise PropertyNotPresent("eigenvalues")
        if spin != 0:
            raise NotImplementedError("Only 'spin=0' is supported")
        return self.fireball.eigenvalues[kpt]

    def get_eigenvectors(self, kpt=0, spin=0) -> NDArray[np.float64] | NDArray[np.complex128]:
        """Get the coefficients for each wave function.

        Parameters
        ----------
        kpt : int
            Index of the k-point to obtain the eigenvectors. Check ``Fireball.get_ibz_k_points()``.
            By default takes the first (``kpt = 0``).
        spin : int
            Spin index for the eigenvalues. Currently dummy as no spin polarisation is implemented.

        Returns
        -------
        NDArray[float] | NDArray[complex]
            Matrix with the eigenvectors. Each column are the coefficients of
            that wavefunction.

        Raises
        ------
        PropertyNotPresent
            If any computation has been done and eigenvectors were not yet computed.
        IndexError
            If the an out-of-bounds k-point index is requested.
        NotImplementedError
            If ``spin != 0`` is requested.
        """
        if self.fireball is None:
            raise PropertyNotPresent("eigenvectors")
        if spin != 0:
            raise NotImplementedError("Only 'spin=0' is supported")
        return self.fireball.eigenvectors[kpt] if not self.fireball.kpoints.isgamma else np.real(self.fireball.eigenvectors[kpt])

    def get_fermi_level(self) -> float:
        """Get the Fermi level in electronvolts.

        Returns
        -------
        float
            Fermi energy in units of eV.

        Raises
        ------
        PropertyNotPresent
            If any computation has been done and the Fermi level was not yet computed.
        """
        if self.fireball is None:
            raise PropertyNotPresent("fermi_level")
        return self.fireball.fermi_level

    def get_ibz_k_points(self) -> NDArray[np.float64]:
        """Get the k-points used for computation.
        Note that there may be less than imputed as redundant k-points are deleted.

        Returns
        -------
        NDArray[float]
            Array with the coordinates of each k-point in inverse angstroms

        Raises
        ------
        PropertyNotPresent
            If any computation has been done and k-points were not yet computed.
        """
        if self.fireball is None:
            raise PropertyNotPresent("ibz_kpoints")
        self.results.update({"ibz_kpoints": self.fireball.kpoints.coords})
        return self.fireball.kpoints.coords

    def get_k_point_weights(self) -> NDArray[np.float64]:
        """Get the weights of the k-points used for computation.
        Note that there may be less than imputed as redundant k-points are deleted.

        Returns
        -------
        NDArray[float]
            Array with the weights of each k-point.

        Raises
        ------
        PropertyNotPresent
            If the any computation has been done and k-point weights were not yet computed.
        """
        if self.fireball is None:
            raise PropertyNotPresent("kpoint_weights")
        self.results.update({"kpoint_weights": self.fireball.kpoints.weights})
        return self.fireball.kpoints.weights

    def get_number_of_bands(self) -> int:
        """Get the number of bands.

        Returns
        -------
        int
            Number of bands

        Raises
        ------
        PropertyNotPresent
            If the any computation has been done and the number of bands is not yet computed.
        """
        if self.fireball is None:
            raise PropertyNotPresent("shell_charges")
        return int(self.fireball.nbands)

    def get_number_of_shells(self) -> int:
        """Get the number of shells.

        Returns
        -------
        int
            Number of shells

        Raises
        ------
        PropertyNotPresent
            If the any computation has been done and the number of shells is not yet computed.
        """
        if self.fireball is None:
            raise PropertyNotPresent("shell_charges")
        return self.fireball.maxshells

    def get_number_of_spins(self) -> int:
        """Get the number of spins.

        Returns
        -------
        int
            Number of spins (always 1)
        """
        return self.nspin

    def get_shell_charges(self) -> NDArray[np.float64]:
        """Get the charges of each shell if computed.

        Returns
        -------
        NDArray[float]
                Array with the charges of each shell.
                A null charge represents that shell is not applicable to the corresponding atom.

        Raises
        ------
        PropertyNotPresent
            If the any computation has been done and the shell charges are not yet computed.
        """
        if self.fireball is None:
            raise PropertyNotPresent("shell_charges")
        return self.fireball.shell_charges

    def fix_charges(self) -> None:
        """Fix shell charges for following computations
        """
        self.isfix_charges = True

    def unfix_charges(self) -> None:
        """Unfix shell charges for following computations
        """
        self.isfix_charges = False

    def embed(self, q_p, rc=0.1, rc2=1e200, width=1.0) -> PointChargePotential:
        return PointChargePotential(q_p, rc=rc, rc2=rc2, width=width)

    def _init_system(self, atoms, initial_charges=None) -> BaseFireball:
        atomsystem = AtomSystem(species=set(atoms.get_chemical_symbols()),
                                    numbers=atoms.get_atomic_numbers(),
                                    positions=atoms.get_positions(),
                                    a1=atoms.cell[0] if atoms.pbc[0] else None,
                                    a2=atoms.cell[1] if atoms.pbc[1] else None,
                                    a3=atoms.cell[2] if atoms.pbc[2] else None)
        fdatafiles = FDataFiles(fdata=self.fdata,
                                atomsystem=atomsystem)
        kpoints = KPoints(kpts=self.kpts,
                          atomsystem=atomsystem,
                          gamma=self.gamma)
        kwargs = self._kwargs
        if initial_charges is not None:
            kwargs["initial_charges"] = initial_charges
        return BaseFireball(atomsystem=atomsystem,
                            fdatafiles=fdatafiles,
                            kpoints=kpoints,
                            verbose=self.verbose,
                            lazy=self.lazy,
                            **kwargs)

    def calculate(self, atoms=None, properties=["energy"], system_changes=all_changes) -> None:
        Calculator.calculate(self, atoms, properties, system_changes)
        assert atoms is not None

        global _fb_owner
        if "numbers" in system_changes:
            self.fireball = self._init_system(atoms)
        elif "cell" in system_changes or "pbc" in system_changes:
            assert self.fireball is not None
            self.fireball = self._init_system(atoms, self.fireball.shell_charges)
        elif _fb_owner is None or _fb_owner != self._init_time:
            self.fireball = self._init_system(atoms)
        elif "positions" in system_changes:
            assert self.fireball is not None
            self.fireball.update_coords(atoms.get_positions())
        _fb_owner = self._init_time

        # Compute energy, fermi_level, eigenvalues, charges and shell_charges always
        assert self.fireball is not None
        self.fireball.run_scf(self.isfix_charges)
        self.results.update({"energy": self.fireball.energy,
                             "free_energy": self.fireball.free_energy,
                             "fermi_level": self.fireball.fermi_level,
                             "charges": self.fireball.charges,
                             "shell_charges": self.fireball.shell_charges,
                             "eigenvalues": self.fireball.eigenvalues})

        if "forces" in properties:
            self.fireball.calc_forces(self.isfix_charges)
            self.results.update({"forces": self.fireball.forces})


class PointChargePotential:
    def __init__(self, charges, positions=None, rc=0.2, rc2=np.inf, width=1.0) -> None:
        """Point-charge potential.

        charges: list of float
            Charges in units of `|e|`.
        positions: (N, 3)-shaped array-like of float
            Positions of charges in Angstrom.  Can be set later.
        rc: float
            Inner cutoff for Coulomb potential in Angstrom.
        rc2: float
            Outer cutoff for Coulomb potential in Angstrom.
        width: float
            Width for cutoff function for Coulomb part.

        For r < rc, 1 / r is replaced by a third order polynomial in r^2 that
        has matching value, first derivative, second derivative and integral.

        For rc2 - width < r < rc2, 1 / r is multiplied by a smooth cutoff
        function (a third order polynomium in r).

        You can also give rc a negative value.  In that case, this formula
        is used::

            (r^4 - rc^4) / (r^5 - |rc|^5)

        for all values of r - no cutoff at rc2!
        """
        self.charges = np.ascontiguousarray(charges, dtype=np.float64)
        self.n = self.charges.shape[0]
        if self.charges.shape != (self.n,):
            raise ValueError("Parameter ``charges`` must be an array with natoms elements")
        self.rc = np.float64(rc)
        self.rc2 = np.float64(rc2)
        self.width = np.float64(width)

        self.positions = None
        if positions is not None:
            self.set_positions(positions)

        if np.abs(self.charges).max() < 1e-14:
            warnings.warn("No charges!")
        if self.rc < 0.0 and self.rc2 < np.inf:
            warnings.warn("Long range cutoff chosen but will not be applied\
                           for negative inner cutoff values!")

    def set_positions(self, positions, **kwargs) -> None:
        """Update positions."""
        positions = np.ascontiguousarray(positions, dtype=np.float64)
        if positions.shape != (self.n, 3):
            raise ValueError("Parameter ``positions`` must be a 2D array with dimensions natoms x 3")

        if self.positions is None:
            set_qmmm(positions.T, self.charges, self.rc, self.rc2, self.width)
        else:
            update_qmmm(positions.T)
        self.positions = positions

    def get_forces(self, calc: Fireball) -> NDArray[np.float64]:
        """Calculate forces from QM charge density on point-charges."""
        forces = np.zeros((self.n, 3), dtype=np.float64, order="C")
        get_qmmm_forces(forces.T)
        return forces
