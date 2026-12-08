from __future__ import annotations
from copy import deepcopy
from typing import SupportsFloat, SupportsInt
import warnings

from numpy.typing import ArrayLike
import numpy as np

from fireballpy._errors import raise_fb_error, type_check
from fireballpy._correction import Correction
from fireballpy.fdata import FDataFiles
from fireballpy.atoms import AtomSystem
from fireballpy.kpoints import KPoints
from fireballpy.options import ChargesMethod, DipoleMethod, MixerMethod, FixShellsMethod

from ase import Atoms

from fireballpy._fireball import (set_options,
                                  set_ewald,
                                  set_initial_charges,
                                  set_fix_shells,
                                  call_allocate_system,
                                  scf,
                                  get_initial_charges,
                                  calc_forces)

DEFAULT_EWALD = {'cutoff': np.float64(8.0),
                 'grid_spacing': np.float64(0.2),
                 'order': 8,
                 'table_order': 6}
DEFAULT_MIXER = {'method': MixerMethod.JOHNSON,
                 'max_iter': 200,
                 'mix_order': 6,
                 'beta': np.float64(0.1),
                 'tol': np.float64(1e-8),
                 'w0': np.float64(0.01)}


class BaseFireball:
    """Base Fireball class to be interfaced with any high-level package such as ASE.

    Parameters
    ----------
    atomsystem : AtomSystem
        Class with all the information of species, atomic numbers,
        positions and cell of the system.
    fdatafiles : FDataFiles
        Class with all the information on the location of the basis functions.
    kpoints : KPoints
        Class with all the information of the coordinates of the k-points as well
        as their associated weights.
    verbose : bool, optional
        If ``True`` information of the convergence of the SCF loop will be printed on screen.
        Default is ``False``.
    lazy : bool, optional
        Whether to load or not all the species in the FData. Default is ``True``.
    total_charge : int, optional
        Total charge of the system in elementary charge units (1 extra electron would be ``total_charge = -1``).
        By default this is 0.
    electronic_temperature: float, optional
        Temperature applied to the self-consistent loop to avoid problems with the Fermi function.
        By default this is 100.0.
    correction : dict | bool | None, optional
        By default (``None``) will apply DFT3 correction for the selected
        FData if optimized parameters are available
        (see ``available_fdatas()``).
        Also, it may be a dictionary with the parameters for DFTD3 correction
        The dictionary must contain the keys ``'kind'`` (right now it can only
        be ``'dftd3'``), ``'damping'`` and either ``'method'`` or
        ``'params_tweaks'``. It may be forcefully shut down by providing ``False``.
        For more information, see
        `Simple DFT-D3 documentation <https://dftd3.readthedocs.io>`_.
    charges_method : ChargesMethod | None, optional
        How the autoconsistency in the charges will be performed.
        By default depends on the FData (``None``).
        If a custom FData is selected, then this parameter must be specified.
        For more information see :ref:`here <charges_methods>`.
    dipole_method : DipoleMethod, optional
        Whether to use (``dipole=DipoleMethod.IMPROVED``) or not
        (``dipole=DipoleMethod.LEGACY``) the improved dipole description.
        By default improved.
    initial_charges : ArrayLike[float], optional
        A (natoms, maxshells) array with the charges of each of the atom shells (0 if no shell for that atom is defined).
    mixer_kws : dict, optional
        Dictionary with the mixer parameters.
        More information :ref:`here <mixer>`.
    ewald_kws : dict, optional
        Grid options of the long-range term for periodic systems with
        ``dipole_method = IMPROVED``: ``'cutoff'`` (real-space cutoff in
        Angstrom, default 8.0), ``'grid_spacing'`` (Angstrom, default 0.2),
        ``'order'`` (B-spline order of the grid charges, used for the
        Hamiltonian and the forces, default 8) and ``'table_order'``
        (B-spline order of the kernel table, used only for the on-site
        long-range term of ``charges_method = STATIONARY_CHARGES``,
        default 6).
    fix_shells : FixShellsMethod | ArrayLike[int] | None, optional
        Which shells are fixed to their neutral charge when
        ``charges_method=ChargesMethod.STATIONARY_CHARGES`` (ignored by the other methods).
        Options: ``FixShellsMethod.AUTO`` or ``None`` (default) fixes every shell with zero neutral
        charge (polarization d shells, excited s'/p' of double basis); ``FixShellsMethod.ONLYD`` fixes
        only l=2 shells; ``FixShellsMethod.NONE`` leaves all shells free. Alternatively, a 0/1 mask
        with one entry per shell in global shell order (shells of atom 1, then atom 2,
        ...; same convention as ``get_shell_ofatom_issh``), where 1 fixes the shell.

    Methods
    -------
    run_scf(fix_charges=False)
        Run the SCF loop and store energy and charge related quantities.
    calc_forces(fix_charges=False)
        Compute the forces and store them.
    update_coords(positions)
        Update the coordinates in the Fortran module.

    Notes
    -----
    If you use this code in a publication please cite us [Lewis2011]_.

    .. [Lewis2011] James. P. Lewis, et al.,
                   "Advances and applications in the FIREBALL ab initio
                   tight-binding molecular-dynamics formalism",
                   *Phys. Status Solidi B*, 248(9):1989-2007, 2011.
                   DOI: `10.1002/pssb.201147259
                   <https://doi.org/10.1002/pssb.201147259>`_

    """
    def __init__(self, *,
                 atomsystem: AtomSystem,
                 fdatafiles: FDataFiles,
                 kpoints: KPoints,
                 verbose: bool = False,
                 lazy: bool = True,
                 total_charge: int = 0,
                 electronic_temperature: float = 100.0,
                 correction: dict | None = None,
                 charges_method: ChargesMethod | None = None,
                 dipole_method: DipoleMethod = DipoleMethod.IMPROVED,
                 initial_charges: ArrayLike | None = None,
                 mixer_kws: dict | None = None,
                 ewald_kws: dict | None = None,
                 fix_shells: FixShellsMethod | ArrayLike | None = None) -> None:

        # Init variables
        self.scf_computed = False
        self.forces_computed = False

        # Type safety
        type_check(atomsystem, AtomSystem, 'atomsystem')
        type_check(fdatafiles, FDataFiles, 'fdatafiles')
        type_check(kpoints, KPoints, 'kpoints')
        type_check(verbose, bool, 'verbose')
        type_check(total_charge, int, 'total_charge')

        # Save everything to self
        self.fdatafiles = fdatafiles
        self.atomsystem = atomsystem
        self.kpoints = kpoints
        self.verbose = verbose
        self.total_charge = total_charge
        self.electronic_temperature = electronic_temperature
        self.dipole_method = dipole_method

        if electronic_temperature < 0.0:
            raise ValueError("Parameter ``electronic_temperature`` must be positive or zero.")

        # Convenient aliases
        self.natoms = self.atomsystem.n
        self.nkpts = self.kpoints.n

        # Get charges method
        if charges_method is None:
            self.charges_method = self.fdatafiles.get_charges_method()
        else:
            self.charges_method = charges_method

        # Address correction
        self.correction = None
        if correction:
            type_check(correction, dict, 'correction', ' if custom parameters are desired')
            self._correction = Correction(atomsystem=self.atomsystem, **correction)
            self.correction = correction
        elif correction is None:
            self.correction = self.fdatafiles.get_correction(self.charges_method)
            if self.correction:
                self._correction = Correction(atomsystem=self.atomsystem, **self.correction)

        # Address mixer
        self.mixer_kws = deepcopy(DEFAULT_MIXER)
        if mixer_kws is not None:
            type_check(mixer_kws, dict, 'mixer_kws')
            try:
                self.mixer_kws = {'method': mixer_kws['method']}
            except KeyError:
                raise ValueError("Parameter ``mixer_kws`` if specified must contain the key ``'method'``.")
            for prop in ['max_iter', 'mix_order', 'beta', 'tol', 'w0']:
                self.mixer_kws[prop] = mixer_kws.get(prop, DEFAULT_MIXER[prop])
        assert isinstance(self.mixer_kws['method'], MixerMethod)
        assert isinstance(self.mixer_kws['max_iter'], SupportsInt)
        assert isinstance(self.mixer_kws['mix_order'], SupportsInt)
        assert isinstance(self.mixer_kws['beta'], SupportsFloat)
        assert isinstance(self.mixer_kws['tol'], SupportsFloat)
        assert isinstance(self.mixer_kws['w0'], SupportsFloat)

        # Address Ewald grid
        self.ewald_kws = deepcopy(DEFAULT_EWALD)
        if ewald_kws is not None:
            type_check(ewald_kws, dict, 'ewald_kws')
            for prop in ewald_kws:
                if prop not in DEFAULT_EWALD:
                    raise ValueError(f"Unknown key ``'{prop}'`` in ``ewald_kws``. Valid keys are {list(DEFAULT_EWALD)}.")
                self.ewald_kws[prop] = ewald_kws[prop]
        assert isinstance(self.ewald_kws['cutoff'], SupportsFloat) and self.ewald_kws['cutoff'] > 0
        assert isinstance(self.ewald_kws['grid_spacing'], SupportsFloat) and self.ewald_kws['grid_spacing'] > 0
        assert isinstance(self.ewald_kws['order'], SupportsInt) and 4 <= self.ewald_kws['order'] <= 12
        assert isinstance(self.ewald_kws['table_order'], SupportsInt) and 4 <= self.ewald_kws['table_order'] <= 12

        # Save variables to modules
        self.fdatafiles.load_fdata(lazy=lazy)
        self.atomsystem.set_coords()
        self.kpoints.set_kpoints()
        self.atomsystem.set_cell()

        # Set Fireball-like options
        set_options(dipole_method=np.int32(self.dipole_method.value),
                    charges_method=np.int32(self.charges_method.value),
                    ismolecule=np.int32(not self.atomsystem.isperiodic),
                    isgamma=np.int32(self.kpoints.isgamma),
                    total_charge=-np.int32(self.total_charge),
                    electronic_temperature=np.float64(self.electronic_temperature),
                    mixer_method=np.int32(self.mixer_kws['method'].value),
                    max_iter=np.int32(self.mixer_kws['max_iter']),
                    mix_order=np.int32(self.mixer_kws['mix_order']),
                    beta=np.float64(self.mixer_kws['beta']),
                    tol=np.float64(self.mixer_kws['tol']),
                    w0=np.float64(self.mixer_kws['w0']))
        set_ewald(cutoff=np.float64(self.ewald_kws['cutoff']),
                  grid_spacing=np.float64(self.ewald_kws['grid_spacing']),
                  order=np.int32(self.ewald_kws['order']),
                  table_order=np.int32(self.ewald_kws['table_order']))

        # Know system size
        self.maxshells = max([self.fdatafiles.nshells[z] for z in self.fdatafiles.nshells])
        self.norbitals = sum([self.fdatafiles.norbitals[z] for z in self.atomsystem.numbers])

        # Address fixed shells for stationary_charges (module state persists between
        # calculators in the same process, hence always set it)
        self.fix_shells = FixShellsMethod.AUTO if fix_shells is None else fix_shells
        nssh_tot = sum([self.fdatafiles.nshells[z] for z in self.atomsystem.numbers])
        if isinstance(self.fix_shells, FixShellsMethod):
            set_fix_shells(np.int32(self.fix_shells.value), np.zeros(1, dtype=np.int32))
        else:
            self.fix_shells = np.ascontiguousarray(self.fix_shells, dtype=np.int32)
            if self.fix_shells.shape != (nssh_tot,):
                raise ValueError("Parameter ``fix_shells`` as a mask must have one entry per shell "
                                 f"(shells of atom 1, then atom 2, ...). Expected shape ({nssh_tot},), "
                                 f"got {self.fix_shells.shape}")
            if not np.isin(self.fix_shells, (0, 1)).all():
                raise ValueError("Parameter ``fix_shells`` as a mask must contain only 0 (free) and 1 (fixed).")
            set_fix_shells(np.int32(3), self.fix_shells)
        self._alloc_arrays()
        call_allocate_system()

        if initial_charges is not None:
            if not isinstance(initial_charges, (tuple, list, np.ndarray)):
                raise ValueError("Parameter ``initial_charges`` need to be coerced into an array.")
            self.initial_charges = np.ascontiguousarray(initial_charges, dtype=np.float64)
            if self.initial_charges.shape != (self.natoms, self.maxshells):
                raise ValueError("Parameter ``initial_charges`` must be a natoms x maxshells array. "
                                 f"Got shape {self.initial_charges.shape}")
            set_initial_charges(self.initial_charges.T)
        else:
            self.initial_charges = np.zeros((self.natoms, self.maxshells), dtype=np.float64, order='C')
            get_initial_charges(self.initial_charges.T)
        self.shell_charges = deepcopy(self.initial_charges)

    def _alloc_arrays(self) -> None:
        self.charges = np.ascontiguousarray(self.natoms * [0.0], dtype=np.float64)
        self.forces = np.zeros((self.natoms, 3), dtype=np.float64, order='C')
        self.eigenvalues = np.zeros((self.nkpts, self.norbitals), dtype=np.float64, order='C')
        self.eigenvectors = np.zeros((self.nkpts, self.norbitals, self.norbitals), dtype=np.complex128, order='C')

    def run_scf(self, fix_charges: bool = False) -> None:
        """Check if SCF is computed, execute the loop if not,
        then store energy, fermi_level, partial charges, shell charges and eigenvalues.

        Parameters
        ----------
        fix_charges : bool
            If ``True`` then only one SCF loop iteration will be performed. If ``False`` (default)
            then it will perform the usual computation.
            In general it is useful to fix the charges when making postprocessing.
        """
        if not self.scf_computed:
            call_allocate_system()
            set_initial_charges(self.shell_charges.T)
            converged, nbands, fb_errno, energy, free_energy, fermi_level, charges = \
                    scf(self.verbose, fix_charges, self.shell_charges.T, self.eigenvalues.T, self.eigenvectors.T)
            if fb_errno != 0:
                raise_fb_error(fb_errno)
            if not converged:
                warnings.warn("SCF loop did not converge. Try incrementing ``'max_iter'`` in ``mixer_kws``", UserWarning)
            self.nbands = nbands
            self.energy = float(energy)
            self.free_energy = float(free_energy)
            self.fermi_level = float(fermi_level)
            self.charges = charges
            self.scf_computed = True
            if self.correction:
                self._correction.correct()
                self.energy += self._correction.energy

    def calc_forces(self, fix_charges: bool = False) -> None:
        """Check if SCF is computed, execute the loop if not,
        then compute and store forces.

        Parameters
        ----------
        fix_charges : bool
            If ``True`` then only one SCF loop iteration will be performed. If ``False`` (default)
            then it will perform the usual computation.
            In general it is useful to fix the charges when making postprocessing.
        """
        self.run_scf(fix_charges)
        if not self.forces_computed:
            fb_errno = calc_forces(self.forces.T)
            if fb_errno != 0:
                raise_fb_error(fb_errno)
            if self.correction:
                self.forces += self._correction.forces
            self.forces_computed = True

    def update_coords(self, positions: ArrayLike) -> None:
        """Update the coordinates in the module.

        Parameters
        ----------
        positions : ArrayLike[float]
            A natoms x 3 array with the new positions in angstroms.
        """
        self.atomsystem.update_coords(positions)
        if self.correction:
            self._correction.update_coords(self.atomsystem)
        self.scf_computed = False
        self.forces_computed = False

def fbobj_from_obj(fbobj: BaseFireball | None, atoms: Atoms | None) -> BaseFireball:
    nonecount = int(fbobj is not None) + int(atoms is not None)
    if nonecount != 1:
        raise ValueError("Only one of the Fireball-providing inputs must be specified.")

    if fbobj is not None:
        type_check(fbobj, BaseFireball, 'fbobj')
        return fbobj
    if atoms is not None:
        type_check(atoms, Atoms, 'atoms')
        if not hasattr(atoms, 'calc') or not hasattr(atoms.calc, 'fireball') or atoms.calc.fireball is None:
            raise ValueError("ASE calculator for parameter ``atoms`` must be ``Fireball``.")
        return atoms.calc.fireball
    raise RuntimeError("Fireball-providing inputs could not be identified.")
