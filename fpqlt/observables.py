'''Analytical inspection helpers for a hexagonal-lattice wavefunction.

Every helper here is a pure function of ``(amplitudes, lattice)`` (and
optionally a momentum grid). None of them invoke the ``compose-physics``
``.so``; the controller's read surface always returns numpy arrays, and
these routines transform those arrays into derived observables.

The available observables:

  * :py:func:`Fourier_Transform` — discrete-Fourier amplitude on the
    momentum grid (a hexagonal Brillouin zone is the natural choice
    but any 2-D grid is accepted).
  * :py:func:`Momentum_Distribution` — :math:`|\\tilde\\psi(k)|^2` on
    the chosen grid.
  * :py:func:`Bulk_Indices` / :py:func:`Edge_Indices` — partition the
    site set by neighbour count.
  * :py:func:`Participation_Ratio` — inverse of the IPR; 1 for a fully
    localised state, N for a maximally delocalised one.
  * :py:func:`Local_Current` — :math:`\\mathrm{Im}(t_{ij}^* u_i^* u_j)`
    along an edge.
  * :py:func:`Hexagonal_Brillouin_Grid` — convenience generator for a
    polar-symmetric momentum grid covering the first Brillouin zone of
    the underlying hexagonal embedding.
  * :py:func:`Honeycomb_BZ_Mask` — boolean mask flagging the in-BZ
    samples of an axis-aligned grid produced by
    :py:func:`Hexagonal_Brillouin_Grid`.
'''

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np


if TYPE_CHECKING:
    from .lattice import HexagonalLatticeGraph


def Fourier_Transform(amplitudes: np.ndarray,
                      planar_coords: np.ndarray,
                      momentum_grid: np.ndarray) -> np.ndarray:
    '''Direct discrete Fourier transform: tilde-psi(k) = sum_i psi_i exp(-i k . r_i).

    AMPLITUDES    : length-N complex array, psi_i.
    PLANAR_COORDS : (N, 2) real array of site positions (lattice plane).
    MOMENTUM_GRID : (..., 2) real array of momentum vectors at which to
                    evaluate the transform. Any leading shape works.

    Returns a complex array with shape MOMENTUM_GRID.shape[:-1].
    '''
    if amplitudes.ndim != 1:
        raise ValueError(f'amplitudes must be 1-D, got shape {amplitudes.shape}')
    site_count: int = amplitudes.shape[0]
    if planar_coords.shape != (site_count, 2):
        raise ValueError(
            f'planar_coords shape {planar_coords.shape} does not match '
            f'(site_count, 2) = ({site_count}, 2)'
        )
    if momentum_grid.ndim < 1 or momentum_grid.shape[-1] != 2:
        raise ValueError(
            f'momentum_grid trailing dim must be 2, got shape {momentum_grid.shape}'
        )
    flat_grid: np.ndarray = momentum_grid.reshape(-1, 2)
    phase_matrix: np.ndarray = flat_grid @ planar_coords.T
    spectral: np.ndarray = np.exp(-1j * phase_matrix) @ amplitudes
    return spectral.reshape(momentum_grid.shape[:-1])


def Momentum_Distribution(amplitudes: np.ndarray,
                          planar_coords: np.ndarray,
                          momentum_grid: np.ndarray) -> np.ndarray:
    '''|tilde-psi(k)|^2 on MOMENTUM-GRID.'''
    spectral: np.ndarray = Fourier_Transform(amplitudes, planar_coords, momentum_grid)
    return np.abs(spectral) ** 2


def Bulk_Indices(lattice: 'HexagonalLatticeGraph') -> tuple[int, ...]:
    '''Return the site indices whose neighbour count equals the interior coordination.'''
    return tuple(
        site_index
        for site_index in range(lattice.total_sites)
        if lattice.Is_Bulk(site_index)
    )


def Edge_Indices(lattice: 'HexagonalLatticeGraph') -> tuple[int, ...]:
    '''Return the site indices on the lattice boundary (under-coordinated sites).'''
    return tuple(
        site_index
        for site_index in range(lattice.total_sites)
        if lattice.Is_Edge_Site(site_index)
    )


def Participation_Ratio(amplitudes: np.ndarray) -> float:
    '''Inverse-participation-ratio-like localisation metric.

    Returns ``(sum |psi|^2)^2 / sum |psi|^4``. A delta state has
    participation ratio 1 (one site carries everything); a uniform
    state has participation ratio N. Values in between report how
    spread-out the wavefunction is.
    '''
    occupancies: np.ndarray = np.abs(amplitudes) ** 2
    fourth: float = float(np.sum(occupancies ** 2))
    second: float = float(np.sum(occupancies))
    if fourth == 0.0:
        return 0.0
    return (second ** 2) / fourth


def Local_Current(amplitudes: np.ndarray,
                  source_index: int,
                  target_index: int,
                  hopping: complex) -> float:
    '''Signed probability current along (source -> target).

    For a Hermitian tight-binding model with hopping t_{ij}, the local
    current along the directed link i -> j is
    :math:`J_{ij} = 2 \\mathrm{Im}(t_{ij}^* u_i^* u_j)`. The factor of 2
    keeps the result consistent with the continuity equation
    :math:`\\partial_t |u_i|^2 = \\sum_j J_{ji}`. The caller supplies
    HOPPING ``= t_{ij}`` (with the sign convention of the source -> target
    direction).
    '''
    contribution: complex = (np.conj(hopping)
                             * np.conj(amplitudes[source_index])
                             * amplitudes[target_index])
    return float(2.0 * contribution.imag)


_BZ_K_RADIUS: float = 4.0 * np.pi / (3.0 * np.sqrt(3.0))
'''Distance from Gamma to a K-point of the honeycomb lattice (corner of the
first Brillouin zone). Computed from the primitive vectors

    a1 = (3/2,  sqrt(3)/2)
    a2 = (3/2, -sqrt(3)/2)

whose dual vectors are b1 = (2 pi/3,  2 pi sqrt(3)/3) and
b2 = (2 pi/3, -2 pi sqrt(3)/3). The K-points sit at e.g.
(b1 - b2)/3 = (0, 4 pi/(3 sqrt(3))) and the five 60-degree rotations of
that vector; each is at distance 4 pi / (3 sqrt(3)).
'''

_BZ_APOTHEM: float = 2.0 * np.pi / 3.0
'''Inscribed-circle radius of the honeycomb first Brillouin zone (the
apothem of the BZ hexagon). Equals (sqrt(3)/2) * |K|.
'''


def Honeycomb_BZ_Mask(grid_size: int,
                      reciprocal_radius: float | None = None) -> np.ndarray:
    '''Boolean mask of axis-aligned grid points that lie inside the first BZ.

    Returns a ``(GRID-SIZE, GRID-SIZE)`` bool ndarray that is ``True`` on
    samples of the square grid ``[-R, R]^2`` whose ``(k_x, k_y)`` lies
    inside (or on the boundary of) the regular ``pointy-top`` hexagon
    centred at Gamma whose corners are the six K-points of the honeycomb
    lattice. The grid layout matches :py:func:`Hexagonal_Brillouin_Grid`
    (numpy ``meshgrid(..., indexing='xy')``).

    RECIPROCAL-RADIUS defaults to ``4 pi / (3 sqrt(3))`` so that the BZ
    corners (the K-points) sit on the grid extent.
    '''
    if grid_size <= 0:
        raise ValueError(f'grid_size must be positive, got {grid_size}')
    radius: float = _BZ_K_RADIUS if reciprocal_radius is None else float(reciprocal_radius)
    axis_values: np.ndarray = np.linspace(-radius, radius, grid_size, dtype=np.float64)
    kx_grid, ky_grid = np.meshgrid(axis_values, axis_values, indexing='xy')
    # The BZ hexagon (pointy-top, corners on +/- y-axis and at +/- 60 deg) is
    # the intersection of three slabs |n_i . k| <= apothem with normal directions
    # (1, 0), (1/2, sqrt(3)/2), (1/2, -sqrt(3)/2). Equivalently:
    half_root_three: float = 0.5 * float(np.sqrt(3.0))
    proj_horizontal: np.ndarray = np.abs(kx_grid)
    proj_upper: np.ndarray = np.abs(0.5 * kx_grid + half_root_three * ky_grid)
    proj_lower: np.ndarray = np.abs(0.5 * kx_grid - half_root_three * ky_grid)
    tolerance: float = 1e-12 * max(radius, 1.0)
    return ((proj_horizontal <= _BZ_APOTHEM + tolerance)
            & (proj_upper <= _BZ_APOTHEM + tolerance)
            & (proj_lower <= _BZ_APOTHEM + tolerance))


def Hexagonal_Brillouin_Grid(grid_size: int,
                             reciprocal_radius: float | None = None) -> np.ndarray:
    '''Build a (GRID-SIZE, GRID-SIZE, 2) momentum grid masked to the first BZ.

    Returns a float64 ndarray of (k_x, k_y) sampling points. The samples
    sit on a regular axis-aligned meshgrid covering the square
    ``[-R, R]^2`` (with R = RECIPROCAL-RADIUS), but every sample whose
    ``(k_x, k_y)`` lies *outside* the regular ``pointy-top`` hexagon
    centred at Gamma whose corners are the six K-points is set to
    ``(NaN, NaN)``.

    The default RECIPROCAL-RADIUS is ``4 pi / (3 sqrt(3))``, the
    K-point distance, so the bounding square exactly circumscribes the
    BZ hexagon. Passing a smaller radius shrinks the bounding square
    (the BZ is not rescaled - we still mask against the same hexagon,
    so points outside the hexagon are still masked, but the grid only
    covers a smaller region).

    Sentinel choice: out-of-BZ points are encoded as
    ``(np.nan, np.nan)``. Downstream Fourier evaluations (see
    :py:func:`Fourier_Transform`) propagate NaN cleanly into the
    spectral output, and Plotly's ``Heatmap`` renders NaN cells as
    transparent. Consumers that want a hard 0 fill can use
    :py:func:`Honeycomb_BZ_Mask` directly.
    '''
    if grid_size <= 0:
        raise ValueError(f'grid_size must be positive, got {grid_size}')
    radius: float = _BZ_K_RADIUS if reciprocal_radius is None else float(reciprocal_radius)
    axis_values: np.ndarray = np.linspace(-radius, radius, grid_size, dtype=np.float64)
    kx_grid, ky_grid = np.meshgrid(axis_values, axis_values, indexing='xy')
    grid: np.ndarray = np.stack([kx_grid, ky_grid], axis=-1).astype(np.float64, copy=False)
    in_bz: np.ndarray = Honeycomb_BZ_Mask(grid_size, radius)
    grid[~in_bz] = np.nan
    return grid
