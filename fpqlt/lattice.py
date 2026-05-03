'''Hexagonal lattice graph topology and the bound-controller surface.

The :class:`HexagonalLatticeGraph` is a regular hexagonal honeycomb patch
of ``6 * polar_depth ** 2`` sites: ``polar_depth + 1`` atoms along each
zigzag side, ``6 * polar_depth`` boundary atoms (degree 2) on a single
closed cycle, and ``6 * polar_depth * (polar_depth - 1)`` interior atoms
(degree 3 with three 120-degree-spaced bonds). All bonds have length 1.

The lattice carries:

  * the topology (sites, neighbours, canonical NN edges, graph distances,
    planar coordinates) — always available and pure;
  * once :py:meth:`Bind` has connected it to a :py:class:`_Physics_Core`,
    a stateful controller surface that exposes site- and edge-addressed
    views over the underlying compose-physics state buffer.

Topology comes from the embed-topology K subprocess: ``Compose(depth=N)``
runs ``k haldane.k <N>`` once and threads the resulting EDGES + COORDS
into both the Python lattice (this class) and the rendered Lisp problem.

Every state-mutating operation flows through the :py:class:`_Physics_Core`'s
``Fire_Channel`` dispatch. The rendered ``.lisp`` declares three channels:
``creation`` (for additive amplitude pokes; one Step per site), ``quench``
(for parameter sets dispatched by integer index into
:py:func:`fpqlt.compose.Parameter_Slot_Order`), and ``phase-kick`` (for
single-site phase rotations). Reads — amplitudes, occupancies, energy,
norm, momentum distribution — are unrestricted; see
:mod:`fpqlt.observables` for the analytical helpers.
'''

from __future__ import annotations

import threading
from collections import deque
from collections.abc import Iterator
from typing import TYPE_CHECKING

import numpy as np

from .compose import Parameter_Slot_Order, Run_Embed_Topology


if TYPE_CHECKING:
    from ._core import _Physics_Core  # pyright: ignore[reportPrivateUsage]


SQRT_THREE_OVER_TWO: float = np.sqrt(3.0) / 2.0


class HexagonalLatticeGraph:
    '''A regular hexagonal honeycomb patch tight-binding lattice graph.'''

    __slots__ = (
        'polar_depth',
        'total_sites',
        'neighbors',
        '_canonical_edges',
        '_edge_index_table',
        '_graph_distance_table',
        '_planar_coords',
        '_bulk_coordination',
        '_parameter_target_index',
        '_core',
        '_lock',
    )

    polar_depth: int
    total_sites: int
    neighbors: tuple[frozenset[int], ...]


    def __init__(
        self,
        polar_depth: int,
        *,
        edges: tuple[tuple[int, int], ...] | None = None,
        coords: tuple[tuple[float, float], ...] | None = None,
    ) -> None:
        '''Construct a depth-N honeycomb-flake lattice.

        EDGES and COORDS, if supplied, fix the topology directly: this is
        the path used by :py:func:`fpqlt.Compose`, which receives both
        from the embed-topology K subprocess and threads them in here
        identically to the Lisp side.

        When EDGES and COORDS are omitted, the constructor falls back to
        invoking the same K subprocess itself, so a lattice can still be
        built standalone for analytical inspection without going through
        the full Compose registration cycle.
        '''
        if polar_depth <= 0:
            raise ValueError(
                f'polar_depth must be a positive integer, got {polar_depth}'
            )

        if edges is None or coords is None:
            edges, coords = Run_Embed_Topology(polar_depth)

        expected_site_count: int = 6 * polar_depth ** 2
        if len(coords) != expected_site_count:
            raise RuntimeError(
                f'embed-topology produced {len(coords)} sites for polar_depth={polar_depth}, '
                f'expected {expected_site_count}'
            )

        self.polar_depth = polar_depth
        self.total_sites = expected_site_count

        planar_coords: np.ndarray = np.empty((self.total_sites, 2), dtype=np.float64)
        for site_index, (coord_x, coord_y) in enumerate(coords):
            planar_coords[site_index, 0] = coord_x
            planar_coords[site_index, 1] = coord_y
        self._planar_coords = planar_coords

        neighbor_sets: list[set[int]] = [set() for _ in range(self.total_sites)]
        canonical_edges_set: set[tuple[int, int]] = set()
        for low_site, high_site in edges:
            if low_site == high_site:
                raise ValueError(f'edge {low_site}-{high_site} is a self-loop')
            if not (0 <= low_site < self.total_sites and 0 <= high_site < self.total_sites):
                raise ValueError(
                    f'edge {low_site}-{high_site} references site outside [0, {self.total_sites})'
                )
            ordered_low: int = min(low_site, high_site)
            ordered_high: int = max(low_site, high_site)
            edge_key: tuple[int, int] = (ordered_low, ordered_high)
            if edge_key in canonical_edges_set:
                raise ValueError(f'duplicate undirected edge {edge_key!r}')
            canonical_edges_set.add(edge_key)
            neighbor_sets[ordered_low].add(ordered_high)
            neighbor_sets[ordered_high].add(ordered_low)
        canonical_edges: list[tuple[int, int]] = sorted(canonical_edges_set)

        self.neighbors = tuple(frozenset(neighbor_set) for neighbor_set in neighbor_sets)
        self._canonical_edges: tuple[tuple[int, int], ...] = tuple(canonical_edges)
        self._edge_index_table: dict[tuple[int, int], int] = {
            edge: edge_index
            for edge_index, edge in enumerate(self._canonical_edges)
        }
        self._graph_distance_table: dict[tuple[int, int], int] = {}
        self._bulk_coordination: int = max(
            (len(neighbor_set) for neighbor_set in self.neighbors),
            default=0,
        )

        self._parameter_target_index: dict[str, int] = {
            slot_name: slot_position
            for slot_position, slot_name in enumerate(
                Parameter_Slot_Order(self.total_sites, len(self._canonical_edges))
            )
        }

        self._core: '_Physics_Core | None' = None
        self._lock: threading.Lock = threading.Lock()


    def Canonical_Edges(self) -> tuple[tuple[int, int], ...]:
        '''Return each undirected NN edge once, ordered (low, high), sorted lexicographically.'''
        return self._canonical_edges


    def Edge_Index(self, first_site: int, second_site: int) -> int:
        '''Return the canonical edge index for the undirected NN edge between two sites.'''
        edge_key: tuple[int, int] = (min(first_site, second_site),
                                     max(first_site, second_site))
        if edge_key not in self._edge_index_table:
            raise KeyError(f'no edge between sites {first_site} and {second_site}')
        return self._edge_index_table[edge_key]


    def Graph_Distance(self, first_site: int, second_site: int) -> int:
        '''Return the graph distance (minimum number of NN edges) between two sites.'''
        if first_site == second_site:
            return 0
        cache_key: tuple[int, int] = (min(first_site, second_site),
                                      max(first_site, second_site))
        if cache_key in self._graph_distance_table:
            return self._graph_distance_table[cache_key]

        visited: set[int] = {first_site}
        frontier: deque[tuple[int, int]] = deque([(first_site, 0)])
        while frontier:
            current_site, current_distance = frontier.popleft()
            for neighbor_index in self.neighbors[current_site]:
                if neighbor_index in visited:
                    continue
                neighbor_distance: int = current_distance + 1
                if neighbor_index == second_site:
                    self._graph_distance_table[cache_key] = neighbor_distance
                    return neighbor_distance
                visited.add(neighbor_index)
                frontier.append((neighbor_index, neighbor_distance))
        raise ValueError(
            f'sites {first_site} and {second_site} are not connected in the lattice graph'
        )


    def Planar_Coords(self) -> np.ndarray:
        '''Return the (N, 2) array of (x, y) planar embedding coordinates per site.'''
        return self._planar_coords.copy()


    def Is_Bulk(self, site_index: int) -> bool:
        '''Return True iff SITE-INDEX has the maximum (interior) neighbour count.'''
        return len(self.neighbors[site_index]) == self._bulk_coordination


    def Is_Edge_Site(self, site_index: int) -> bool:
        '''Return True iff SITE-INDEX has fewer neighbours than the interior coordination.'''
        return not self.Is_Bulk(site_index)


    def Bind(self, core: '_Physics_Core') -> 'HexagonalLatticeGraph':
        '''Attach a physics core to this lattice and return the lattice for chaining.

        After binding, the controller surface (Step, Quench, Ramp,
        Amplitudes, ...) becomes active and per-site / per-edge views
        resolve their slot indices against the core's manifest.
        '''
        with self._lock:
            self._core = core
        return self


    @property
    def is_bound(self) -> bool:
        '''True iff a physics core has been attached via Bind.'''
        return self._core is not None


    def _Require_Core(self) -> '_Physics_Core':
        if self._core is None:
            raise RuntimeError(
                'lattice is unbound: call Bind(core) (or use fpqlt.Compose) '
                'before invoking the controller surface'
            )
        return self._core


    def __len__(self) -> int:
        return self.total_sites


    def __getitem__(self, key: int | tuple[int, int]) -> 'Site | Edge':
        if isinstance(key, int):
            self._Require_Core()
            return Site(self, key)
        self._Require_Core()
        first_site, second_site = key
        return Edge(self, self.Edge_Index(first_site, second_site))


    def __iter__(self) -> Iterator['Site']:
        self._Require_Core()
        for site_index in range(self.total_sites):
            yield Site(self, site_index)


    @property
    def edges(self) -> tuple['Edge', ...]:
        '''Sequence of Edge views, one per canonical NN edge.'''
        self._Require_Core()
        return tuple(Edge(self, edge_index) for edge_index in range(len(self._canonical_edges)))


    def Step(self) -> None:
        '''Advance one time step under the time-evolution rule (compute_update).'''
        self._Require_Core().Step()


    def Initialize(self, amplitudes: np.ndarray) -> None:
        '''Set the full wavefunction vector (length-N complex array).

        State preparation routes through the creation channel. Each
        Fire_Channel call runs one Step, so the routine first quenches
        ``dt`` to 0 (freezing dynamics) and the three rate slots to 0
        (freezing parameter ramps), fires N additive creation pokes to
        write the deltas onto the (zeroed) wavefunction, then restores
        ``dt``. For a fresh lattice (psi=0) this lands the target
        amplitudes exactly; for an already-evolved lattice the routine
        adds the supplied amplitudes to the existing state, so the
        consumer should pass deltas rather than absolute values in that
        case.
        '''
        if amplitudes.shape != (self.total_sites,):
            raise ValueError(
                f'amplitudes shape {amplitudes.shape} does not match '
                f'lattice site count {self.total_sites}'
            )
        core: _Physics_Core = self._Require_Core()
        complex_amplitudes: np.ndarray = amplitudes.astype(np.complex128, copy=False)
        saved_dt: float = core.Read_Slot('dt')
        saved_rates: dict[str, float] = {}
        for rate_slot_name in self._Rate_Slot_Names():
            saved_rates[rate_slot_name] = core.Read_Slot(rate_slot_name)
            self._Fire_Quench(rate_slot_name, 0.0)
        self._Fire_Quench('dt', 0.0)
        try:
            for site_index in range(self.total_sites):
                amplitude_value: complex = complex(complex_amplitudes[site_index])
                core.Fire_Channel({
                    'create_target':  float(site_index),
                    'create_amp_re':  float(amplitude_value.real),
                    'create_amp_im':  float(amplitude_value.imag),
                })
        finally:
            self._Fire_Quench('dt', saved_dt)
            for rate_slot_name, saved_rate_value in saved_rates.items():
                self._Fire_Quench(rate_slot_name, saved_rate_value)


    def _Rate_Slot_Names(self) -> tuple[str, ...]:
        '''Return the names of the ramp-able-parameter rate slots.'''
        return tuple(
            slot_name for slot_name in self._parameter_target_index
            if slot_name.endswith('_rate')
        )


    def _Fire_Quench(self, parameter_slot_name: str, target_value: float) -> None:
        '''Fire the quench channel against a parameter slot named in Parameter_Slot_Order.

        The quench dispatch is 1-indexed: ``quench_target=0`` is the inert
        auto-zero state (every parameter contribution evaluates to 0); to
        quench parameter at position ``p`` in :py:func:`Parameter_Slot_Order`,
        the controller pokes ``quench_target = p + 1``.
        '''
        if parameter_slot_name not in self._parameter_target_index:
            raise KeyError(
                f'parameter slot {parameter_slot_name!r} is not in the canonical '
                f'parameter ordering (see fpqlt.compose.Parameter_Slot_Order)'
            )
        core: _Physics_Core = self._Require_Core()
        core.Fire_Channel({
            'quench_target': float(self._parameter_target_index[parameter_slot_name] + 1),
            'quench_value':  float(target_value),
        })


    def Quench(self, **parameter_targets: float) -> None:
        '''Instantaneously set named global parameters (J0, PhiG, E_ref, dt, t2, ...).

        Each keyword argument names a parameter slot. The dispatch fires
        one quench channel per parameter; each fire is a Step in which
        the targeted parameter is replaced and dynamics evolves under
        the previous parameter values for that single step.
        '''
        for parameter_name, target_value in parameter_targets.items():
            self._Fire_Quench(parameter_name.lower(), float(target_value))


    def Ramp(self, *, duration: float, **parameter_targets: float) -> None:
        '''Linearly ramp ramp-able parameters to their targets over DURATION time units.

        For each parameter named in PARAMETER_TARGETS, the rate slot
        ``<name>_rate`` is set to ``(target - current) / duration``,
        ``round(duration / dt)`` Step calls advance the dynamics under
        the rate-driven parameter motion (the dynamical update law for
        ramp-able parameters is X_next = X + dt * X_rate), and finally
        the rate slot is reset to 0. Parameters not in
        :py:attr:`compose.RAMPABLE_PARAMETER_NAMES` raise.

        If DURATION is 0, falls back to an instantaneous Quench: every
        named parameter is set to its target and no Step calls are run.
        '''
        if duration < 0.0:
            raise ValueError(f'duration must be non-negative, got {duration}')
        if not parameter_targets:
            return

        from .compose import RAMPABLE_PARAMETER_NAMES
        rampable_set: frozenset[str] = frozenset(RAMPABLE_PARAMETER_NAMES)
        for parameter_name in parameter_targets:
            if parameter_name.lower() not in rampable_set:
                raise ValueError(
                    f'parameter {parameter_name!r} is not ramp-able; '
                    f'ramp-able parameters are {tuple(RAMPABLE_PARAMETER_NAMES)}'
                )

        if duration == 0.0:
            self.Quench(**parameter_targets)
            return

        core: _Physics_Core = self._Require_Core()
        dt_value: float = core.Read_Slot('dt')
        if dt_value <= 0.0:
            raise RuntimeError(
                f'lattice dt is {dt_value}; Quench(dt=...) to a positive value before Ramp'
            )

        step_count: int = int(round(duration / dt_value))

        # Set rate slots first. Each Fire_Quench is one Step in which the
        # rate is replaced and dynamics evolves under the previous rates;
        # for fresh-start rate=0 -> new-rate the parameter advances by
        # 0 + dt*rate_new = dt*rate_new in that Step (since the slot's
        # update rule reads the current rate after the channel
        # contribution lands).
        for parameter_name, target_value in parameter_targets.items():
            current_value: float = core.Read_Slot(parameter_name.lower())
            ramp_rate: float = (float(target_value) - current_value) / float(duration)
            self._Fire_Quench(f'{parameter_name.lower()}_rate', ramp_rate)

        # Run additional bare Step calls so the total ramp time is
        # exactly step_count * dt. The rate-set Fire_Quench calls above
        # each consumed one Step under the new rate; we issue
        # (step_count - len(parameter_targets)) bare Steps to cover the
        # remainder. Clamp to zero in the degenerate case where the
        # consumer asks for fewer Steps than rate-slots — the ramp
        # still lands close to target since each rate-set Step itself
        # advanced the parameter by one tick.
        bare_step_count: int = max(0, step_count - len(parameter_targets))
        for _ in range(bare_step_count):
            core.Step()

        # Stop the ramp: zero each rate slot so the parameter is constant
        # again. Each rate-zero Fire_Quench is a Step too, but with
        # rate=0 so the parameter doesn't drift further beyond the
        # one-tick advance under the new rate that lands during that Step.
        for parameter_name in parameter_targets:
            self._Fire_Quench(f'{parameter_name.lower()}_rate', 0.0)


    def Amplitudes(self) -> np.ndarray:
        '''Return the length-N complex amplitude vector as a fresh numpy array.'''
        core: _Physics_Core = self._Require_Core()
        snapshot: np.ndarray = core.State_View()
        amplitudes: np.ndarray = np.empty(self.total_sites, dtype=np.complex128)
        for site_index in range(self.total_sites):
            real_slot_index: int = core.Slot_Index(f'psi_re_{site_index}')
            imag_slot_index: int = core.Slot_Index(f'psi_im_{site_index}')
            amplitudes[site_index] = (snapshot[real_slot_index]
                                      + 1j * snapshot[imag_slot_index])
        return amplitudes


    def Occupancies(self) -> np.ndarray:
        '''Return the length-N real array of |psi_i|^2 occupancies.'''
        return np.abs(self.Amplitudes()) ** 2


    def Norm(self) -> float:
        '''Return sum_i |psi_i|^2.'''
        return float(self.Occupancies().sum())


    def Energy(self) -> float:
        '''Return <psi|H|psi> via the eigenvalue residual at E_ref = 0.

        Reads the residual without firing channels. The residual is
        ``(H psi - E_ref psi)``; subtracting the E_ref term with the
        current E_ref value lets us compute the bare ``<psi|H|psi>``
        without mutating the parameter slot.
        '''
        core: _Physics_Core = self._Require_Core()
        residual: np.ndarray = core.Residual()
        amplitudes: np.ndarray = self.Amplitudes()
        e_ref_value: float = core.Read_Slot('e_ref')
        energy_value: float = 0.0
        for site_index in range(self.total_sites):
            real_residual: float = float(residual[2 * site_index])
            imag_residual: float = float(residual[2 * site_index + 1])
            amplitude_value: complex = complex(amplitudes[site_index])
            occupancy: float = (amplitude_value.real ** 2
                                + amplitude_value.imag ** 2)
            energy_value += (amplitude_value.real * real_residual
                             + amplitude_value.imag * imag_residual
                             + e_ref_value * occupancy)
        return energy_value


    def Read_Parameter(self, parameter_name: str) -> float:
        '''Return the current value of a named global parameter.'''
        core: _Physics_Core = self._Require_Core()
        return core.Read_Slot(parameter_name.lower())


class Site:
    '''View onto one lattice site. Slot indices resolve once at construction.'''

    __slots__ = (
        '_lattice',
        '_index',
        '_real_slot_index',
        '_imag_slot_index',
        '_onsite_slot_index',
    )

    _lattice: HexagonalLatticeGraph
    _index: int
    _real_slot_index: int
    _imag_slot_index: int
    _onsite_slot_index: int


    def __init__(self, lattice: HexagonalLatticeGraph, site_index: int) -> None:
        if site_index < 0 or site_index >= lattice.total_sites:
            raise IndexError(
                f'site index {site_index} out of range [0, {lattice.total_sites})'
            )
        self._lattice = lattice
        self._index   = site_index
        core: _Physics_Core = lattice._Require_Core()  # pyright: ignore[reportPrivateUsage]
        self._real_slot_index   = core.Slot_Index(f'psi_re_{site_index}')
        self._imag_slot_index   = core.Slot_Index(f'psi_im_{site_index}')
        self._onsite_slot_index = core.Slot_Index(f'h_{site_index}')


    @property
    def index(self) -> int:
        return self._index


    @property
    def position(self) -> tuple[float, float]:
        coords: np.ndarray = self._lattice.Planar_Coords()[self._index]
        return float(coords[0]), float(coords[1])


    @property
    def amplitude(self) -> complex:
        '''Read-only tomographic readout of psi_i.'''
        snapshot: np.ndarray = self._lattice._Require_Core().State_View()  # pyright: ignore[reportPrivateUsage]
        return complex(snapshot[self._real_slot_index],
                       snapshot[self._imag_slot_index])


    @property
    def occupancy(self) -> float:
        '''Read-only |psi_i|^2.'''
        amplitude_value: complex = self.amplitude
        return amplitude_value.real ** 2 + amplitude_value.imag ** 2


    @property
    def onsite(self) -> float:
        '''Read-only h_i.'''
        return self._lattice._Require_Core().Read_Slot(f'h_{self._index}')  # pyright: ignore[reportPrivateUsage]


    @property
    def neighbors(self) -> tuple['Site', ...]:
        return tuple(Site(self._lattice, neighbor_index)
                     for neighbor_index in sorted(self._lattice.neighbors[self._index]))


    @property
    def is_bulk(self) -> bool:
        return self._lattice.Is_Bulk(self._index)


    def Quench(self, *, onsite: float | None = None) -> None:
        '''Instantaneously set the onsite potential h_i (controller-mediated dispatch).'''
        if onsite is not None:
            self._lattice._Fire_Quench(f'h_{self._index}', float(onsite))  # pyright: ignore[reportPrivateUsage]


    def Ramp(self, *, onsite: float | None = None, tau: float | None = None) -> None:
        '''V1 alias of Quench (tau ignored). v2 will integrate a gradual ramp.'''
        del tau
        self.Quench(onsite=onsite)


    def Phase_Kick(self, *, angle: float) -> None:
        '''Rotate this site's amplitude by ANGLE radians via the phase-kick channel.

        Pokes ``phase_kick_target = self.index + 1`` (1-indexed dispatch
        matches the channel's auto-zero-safe convention) and
        ``phase_kick_angle = angle``, then runs one Step. The targeted
        amplitude rotates as ``psi -> exp(i*angle) * psi``; every other
        site is identity. The phase-kick is one Step and therefore the
        Schroedinger dynamics evolves under the previous parameters for
        that single step alongside the rotation; consumers that want a
        clean isolated kick should pre-quench ``dt`` to 0.
        '''
        core: _Physics_Core = self._lattice._Require_Core()  # pyright: ignore[reportPrivateUsage]
        core.Fire_Channel({
            'phase_kick_target': float(self._index + 1),
            'phase_kick_angle':  float(angle),
        })


class Edge:
    '''View onto one undirected NN edge. Slot index resolves once at construction.'''

    __slots__ = (
        '_lattice',
        '_edge_index',
        '_endpoints',
        '_phase_slot_index',
    )

    _lattice: HexagonalLatticeGraph
    _edge_index: int
    _endpoints: tuple[int, int]
    _phase_slot_index: int


    def __init__(self, lattice: HexagonalLatticeGraph, edge_index: int) -> None:
        canonical_edges: tuple[tuple[int, int], ...] = lattice.Canonical_Edges()
        if edge_index < 0 or edge_index >= len(canonical_edges):
            raise IndexError(
                f'edge index {edge_index} out of range [0, {len(canonical_edges)})'
            )
        self._lattice    = lattice
        self._edge_index = edge_index
        self._endpoints  = canonical_edges[edge_index]
        core: _Physics_Core = lattice._Require_Core()  # pyright: ignore[reportPrivateUsage]
        self._phase_slot_index = core.Slot_Index(f'chi_{edge_index}')


    @property
    def edge_index(self) -> int:
        return self._edge_index


    @property
    def endpoints(self) -> tuple[int, int]:
        return self._endpoints


    @property
    def graph_distance(self) -> int:
        return self._lattice.Graph_Distance(self._endpoints[0], self._endpoints[1])


    @property
    def phase(self) -> float:
        '''Read-only chi_e.'''
        return self._lattice._Require_Core().Read_Slot(f'chi_{self._edge_index}')  # pyright: ignore[reportPrivateUsage]


    def Quench(self, *, phase: float | None = None) -> None:
        '''Instantaneously set the chiral phase chi_e (controller-mediated dispatch).'''
        if phase is not None:
            self._lattice._Fire_Quench(f'chi_{self._edge_index}', float(phase))  # pyright: ignore[reportPrivateUsage]


    def Ramp(self, *, phase: float | None = None, tau: float | None = None) -> None:
        '''V1 alias of Quench (tau ignored). v2 will integrate a gradual ramp.'''
        del tau
        self.Quench(phase=phase)
