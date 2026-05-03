'''Generate compose-physics Lisp source for the Haldane model on a hexagonal flake.

The :py:func:`Render_Problem` function templates a complete ``.lisp``
problem authored against ``:compose-physics/quantum`` for a hexagonal
honeycomb flake of chosen polar depth. Topology (vertex count, NN edges,
planar coordinates) is supplied by the caller — typically the result of
running ``k embed-topology/topologies/haldane.k <depth>`` and parsing
its EDGES + COORDS stdout. The Hamiltonian itself is the Haldane model:
nearest-neighbour real hopping J0 (decorated with a per-edge phase chi_e
that defaults to 0) plus complex next-nearest-neighbour hopping
t2 * exp(i s PhiG) where s = ±1 is the chirality sign of the NNN pair
(derived from the cross product of the two NN bond vectors meeting at
the shared NN site).

The rendered Lisp does not perform any real/imag splitting, edge sign
casing, or update-rule unrolling. The lowering to standard 7-primitive
IR happens during macro expansion in SBCL via :compose-physics/quantum.

State preparation and parameter mutation flow through compute_update via
channel pokes. The Python controller (fpqlt/lattice.py) writes channel
input slots and fires Step; channel auto-zero specs reset the inputs at
the end of each Step. Channels emitted by Render_Problem:

  creation    — additive amplitude poke (Initialize)
  quench      — instantaneous parameter set (Quench, set-rate plumbing)
  phase-kick  — single-site phase rotation psi_k -> e^{i theta} psi_k

Ramp-able parameters (J0, PhiG, t2) carry companion <name>_rate slots
whose dynamical update is X_next = X + dt * X_rate. The rate slots are
included in the quench channel's parameter list so the Python
controller can poke them via the same mechanism it uses for direct
parameter sets.
'''

from __future__ import annotations

import argparse
import os
import subprocess
from pathlib import Path


GOLDEN_RATIO: float = (1.0 + 5.0 ** 0.5) / 2.0
'''Retained as a module-level constant for downstream observable code that
still references the v1 FPQLT decay law. Not used by the Haldane render.
'''


# Slot labels for ramp-able parameters. Each name in this tuple has a
# corresponding ``<name>_rate`` slot rendered alongside it; the
# parameter slot order interleaves the parameter and its rate companion.
RAMPABLE_PARAMETER_NAMES: tuple[str, ...] = ('j0', 'phig', 't2')


_EMBED_TOPOLOGY_K_SCRIPT: Path = Path(
    '/home/javier/Desktop/Computational_Physics/n-Op/embed-topology/topologies/haldane.k'
)
_K_BINARY: str = 'k'


def _Format_Double_Literal(value: float) -> str:
    '''Render a Python float as an SBCL double-precision literal.'''
    return f'{value:.17e}'.replace('e', 'd')


def Parameter_Slot_Order(site_count: int, edge_count: int) -> tuple[str, ...]:
    '''Canonical list of parameter slot names in the order the quench channel
    dispatches over them. Both compose.py (rendering) and lattice.py
    (controller) use this function so the integer target indices agree by
    construction.

    Order:
      J0, PhiG, E_ref, dt, t2,
      J0_rate, PhiG_rate, t2_rate,
      h_0, ..., h_{N-1},
      chi_0, ..., chi_{M-1}

    The four global Hamiltonian parameters (J0, PhiG, E_ref, dt) lead the
    list, followed by the NNN-coupling t2 and the per-parameter rate
    slots for the three ramp-able quantities (J0, PhiG, t2). Per-site
    onsite potentials h_i and per-NN-edge phases chi_e then exhaust the
    list. ``dt`` is in this list so the controller can quench it to 0
    around state-preparation pokes.
    '''
    return (
        ('j0', 'phig', 'e_ref', 'dt', 't2')
        + tuple(f'{name}_rate' for name in RAMPABLE_PARAMETER_NAMES)
        + tuple(f'h_{site_index}' for site_index in range(site_count))
        + tuple(f'chi_{edge_index}' for edge_index in range(edge_count))
    )


def Run_Embed_Topology(
    polar_depth: int,
    *,
    k_binary: str = _K_BINARY,
    topology_script: Path = _EMBED_TOPOLOGY_K_SCRIPT,
) -> tuple[tuple[tuple[int, int], ...], tuple[tuple[float, float], ...]]:
    '''Run the embed-topology K subprocess for the Haldane honeycomb flake.

    Invokes ``k haldane.k <polar_depth>`` and parses its stdout into
    ``(edges, coords)``:

      * ``edges``  is a tuple of ``(low, high)`` integer pairs, one per
        undirected NN edge, with ``low < high``.
      * ``coords`` is a tuple of ``(x, y)`` planar coordinate pairs, one
        per vertex, in vertex-index order.

    The two tuples are the compose-physics-side topology data the caller
    wants to thread into both the Python lattice controller and the
    rendered Lisp.
    '''
    if polar_depth <= 0:
        raise ValueError(f'polar_depth must be a positive integer, got {polar_depth}')
    if not topology_script.is_file():
        raise FileNotFoundError(f'embed-topology K script missing: {topology_script}')

    completed: subprocess.CompletedProcess[str] = subprocess.run(
        [k_binary, str(topology_script), str(polar_depth)],
        check=False,
        capture_output=True,
        text=True,
        env={**os.environ},
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f'embed-topology K subprocess failed (returncode={completed.returncode}):\n'
            f'stdout:\n{completed.stdout}\n'
            f'stderr:\n{completed.stderr}'
        )

    edges_list: list[tuple[int, int]] = []
    coords_list: list[tuple[float, float]] = []
    section: str = ''
    for raw_line in completed.stdout.splitlines():
        line: str = raw_line.strip()
        if not line:
            continue
        if line == 'EDGES':
            section = 'edges'
            continue
        if line == 'COORDS':
            section = 'coords'
            continue
        tokens: list[str] = line.split()
        if section == 'edges':
            if len(tokens) != 2:
                raise ValueError(f'malformed edge line {line!r}')
            low_site: int = int(tokens[0])
            high_site: int = int(tokens[1])
            if low_site >= high_site:
                raise ValueError(f'edge {low_site}-{high_site} has low >= high')
            edges_list.append((low_site, high_site))
        elif section == 'coords':
            if len(tokens) != 2:
                raise ValueError(f'malformed coords line {line!r}')
            coords_list.append((float(tokens[0]), float(tokens[1])))
        else:
            raise ValueError(f'unexpected line {line!r} before EDGES/COORDS header')

    return tuple(edges_list), tuple(coords_list)


def NNN_Triangulation(
    edges: tuple[tuple[int, int], ...],
    coords: tuple[tuple[float, float], ...],
) -> tuple[tuple[int, int, int, int], ...]:
    '''Enumerate next-nearest-neighbour pairs derived from a NN topology.

    Given the NN-only adjacency (EDGES) and planar coordinates (COORDS),
    return one (low_site, high_site, mediator_site, chirality_sign) tuple
    per undirected NNN pair. ``low_site < high_site`` for canonical
    ordering. ``mediator_site`` is the shared NN site k connecting the
    NNN pair (i, j) — ``(i, k)`` and ``(k, j)`` are both NN edges. The
    chirality sign is +1 (clockwise) or -1 (counter-clockwise) under the
    convention

        sign(z-component of (r_k - r_low) x (r_high - r_k))

    A consumer Hamiltonian uses this sign to attach phase
    ``+ϕ`` (sign = +1) or ``-ϕ`` (sign = -1) to the directed hop
    low -> high, mirrored on high -> low.

    For each unordered NNN pair, only one mediator is recorded; on a
    bipartite honeycomb each (A, A') and (B, B') pair shares exactly one
    NN, so the choice is unambiguous.
    '''
    site_count: int = len(coords)
    neighbor_table: list[set[int]] = [set() for _ in range(site_count)]
    for low_site, high_site in edges:
        neighbor_table[low_site].add(high_site)
        neighbor_table[high_site].add(low_site)

    nnn_records: list[tuple[int, int, int, int]] = []
    seen_pairs: set[tuple[int, int]] = set()
    for mediator_site in range(site_count):
        mediator_neighbors: list[int] = sorted(neighbor_table[mediator_site])
        for first_position in range(len(mediator_neighbors)):
            for second_position in range(first_position + 1, len(mediator_neighbors)):
                first_neighbor: int = mediator_neighbors[first_position]
                second_neighbor: int = mediator_neighbors[second_position]
                low_site: int = min(first_neighbor, second_neighbor)
                high_site: int = max(first_neighbor, second_neighbor)
                pair_key: tuple[int, int] = (low_site, high_site)
                if pair_key in seen_pairs:
                    continue
                seen_pairs.add(pair_key)
                # Sign of z-component of (r_k - r_low) x (r_high - r_k)
                k_x, k_y = coords[mediator_site]
                low_x,  low_y  = coords[low_site]
                high_x, high_y = coords[high_site]
                first_dx:  float = k_x - low_x
                first_dy:  float = k_y - low_y
                second_dx: float = high_x - k_x
                second_dy: float = high_y - k_y
                cross_z: float = first_dx * second_dy - first_dy * second_dx
                chirality_sign: int = 1 if cross_z > 0.0 else -1
                nnn_records.append((low_site, high_site, mediator_site, chirality_sign))

    return tuple(nnn_records)


def _Render_NN_Edge_Entry(edge_index: int, low_site: int, high_site: int) -> str:
    '''Format one nearest-neighbour edge entry for the Haldane Hamiltonian.

    NN hopping magnitude is J0; phase is the per-edge chi_e slot (which
    defaults to 0 in a fresh state). The phase plumbing keeps the v1
    Edge.Quench(phase=...) controller surface alive — consumers that
    want a global flux on NN bonds set chi_e on the relevant edges.
    '''
    return (
        f'         (list :endpoints \'({low_site} {high_site})\n'
        f'               :hopping (complex-hopping\n'
        f'                         :magnitude J0\n'
        f'                         :phase     (aref chi {edge_index})))'
    )


def _Render_NNN_Edge_Entry(low_site: int, high_site: int, chirality_sign: int) -> str:
    '''Format one next-nearest-neighbour edge entry for the Haldane Hamiltonian.

    NNN hopping magnitude is t2; phase is +PhiG (chirality_sign = +1) or
    -PhiG (chirality_sign = -1). The NNN structure is geometric and the
    consumer Hamiltonian sees a single, undirected (low -> high) edge
    with the appropriate signed phase.
    '''
    sign_literal: str = _Format_Double_Literal(float(chirality_sign))
    return (
        f'         (list :endpoints \'({low_site} {high_site})\n'
        f'               :hopping (complex-hopping\n'
        f'                         :magnitude t2\n'
        f'                         :phase     (scale {sign_literal} PhiG)))'
    )


def _Render_Parameter_Slot_Form(site_count: int, edge_count: int) -> str:
    '''Render the parameter-slots list passed to the rendered quench-channel.'''
    parts: list[str] = []
    for slot_name in Parameter_Slot_Order(site_count, edge_count):
        if slot_name == 'j0':
            parts.append('J0')
        elif slot_name == 'phig':
            parts.append('PhiG')
        elif slot_name == 'e_ref':
            parts.append('E_ref')
        elif slot_name == 'dt':
            parts.append('dt')
        elif slot_name == 't2':
            parts.append('t2')
        elif slot_name in {f'{name}_rate' for name in RAMPABLE_PARAMETER_NAMES}:
            parts.append(slot_name)
        elif slot_name.startswith('h_'):
            parts.append(f'(aref h {int(slot_name[2:])})')
        elif slot_name.startswith('chi_'):
            parts.append(f'(aref chi {int(slot_name[4:])})')
        else:
            raise AssertionError(f'unknown parameter slot {slot_name!r}')
    return '(list ' + ' '.join(parts) + ')'


def Render_Problem(
    polar_depth: int,
    *,
    edges: tuple[tuple[int, int], ...],
    coords: tuple[tuple[float, float], ...],
) -> str:
    '''Render a complete fpqlt-d<N> compose-physics problem as Lisp source.

    EDGES and COORDS come from the embed-topology K subprocess (see
    :py:func:`Run_Embed_Topology`). NNN structure is derived from EDGES
    and COORDS via :py:func:`NNN_Triangulation`. The rendered Lisp:

      * declares an amplitude group, real-array h, real-array chi, and
        the global parameters (J0, PhiG, E_ref, dt, t2, J0_rate, PhiG_rate,
        t2_rate, time);
      * builds the Haldane tight-binding Hamiltonian (NN with magnitude
        J0 and per-edge phase chi_e; NNN with magnitude t2 and signed
        PhiG phase);
      * declares the three ramp-able parameter dynamics
        (J0_next = J0 + dt * J0_rate, etc.);
      * registers creation, quench, and phase-kick channels;
      * threads the eigenvalue residual.
    '''
    if polar_depth <= 0:
        raise ValueError(f'polar_depth must be a positive integer, got {polar_depth}')

    site_count: int = len(coords)
    edge_count: int = len(edges)

    nnn_records: tuple[tuple[int, int, int, int], ...] = NNN_Triangulation(edges, coords)

    onsite_list: str = '(list ' + ' '.join(
        f'(aref h {site_index})' for site_index in range(site_count)
    ) + ')'

    nn_edge_lines: list[str] = []
    for edge_index, (low_site, high_site) in enumerate(edges):
        nn_edge_lines.append(_Render_NN_Edge_Entry(edge_index, low_site, high_site))

    nnn_edge_lines: list[str] = []
    for low_site, high_site, _, chirality_sign in nnn_records:
        nnn_edge_lines.append(_Render_NNN_Edge_Entry(low_site, high_site, chirality_sign))

    edge_entries: list[str] = nn_edge_lines + nnn_edge_lines
    edges_block: str = '(list\n' + '\n'.join(edge_entries) + ')'

    parameter_slot_form: str = _Render_Parameter_Slot_Form(site_count, edge_count)

    rampable_specs: list[str] = []
    for parameter_name in RAMPABLE_PARAMETER_NAMES:
        # Render-Lisp form of the named parameter (e.g. j0 -> J0).
        parameter_lisp_symbol: str = {
            'j0':   'J0',
            'phig': 'PhiG',
            't2':   't2',
        }[parameter_name]
        rate_slot: str = f'{parameter_name}_rate'
        rampable_specs.append(
            f'                      (list (declare-ramp-able\n'
            f'                              :parameter {parameter_lisp_symbol}\n'
            f'                              :rate      {rate_slot}\n'
            f'                              :dt        dt))'
        )
    rampable_block: str = '\n'.join(rampable_specs)

    package_name: str = f'fpqlt-d{polar_depth}'
    return f''';;; Haldane single-excitation Hamiltonian on the hexagonal honeycomb flake
;;; at polar depth {polar_depth} ({site_count} sites, {edge_count} undirected NN edges,
;;; {len(nnn_records)} NNN pairs).
;;;
;;; Generated by fpqlt.compose. See fpqlt-calibration/README for the
;;; lifecycle (Compose -> register -> bind -> Fire_Channel / Step / read).
;;;
;;; Topology (EDGES + COORDS) was supplied by the embed-topology K
;;; subprocess (k haldane.k {polar_depth}); NNN pairs and chirality phases were
;;; derived geometrically by Python from the NN topology.

(defpackage :{package_name}
  (:use :common-lisp :compose-physics :compose-physics/quantum)
  (:shadowing-import-from :compose-physics #:apply))

(in-package :{package_name})


(defparameter cl-user::*problem*
  (with-quantum-state ((amplitudes psi {site_count})
                       (real-array h {site_count})
                       (real-array chi {edge_count})
                       (real J0 PhiG E_ref dt t2 time)
                       (real J0_rate PhiG_rate t2_rate)
                       (real create_target create_amp_re create_amp_im)
                       (real quench_target quench_value)
                       (real phase_kick_target phase_kick_angle))
    (let* ((hamiltonian
             (graph-tight-binding-hamiltonian
              :amplitudes psi
              :onsite {onsite_list}
              :edges {edges_block}))
           (creation
             (creation-channel
              :amplitudes psi
              :target-input  create_target
              :amp-real-input create_amp_re
              :amp-imag-input create_amp_im))
           (quench
             (quench-channel
              :parameter-slots {parameter_slot_form}
              :target-input quench_target
              :value-input  quench_value))
           (phase-kick
             (phase-kick-channel
              :amplitudes psi
              :target-input phase_kick_target
              :angle-input  phase_kick_angle)))
      (make-quantum-problem
       :name "{package_name}"
       :slot-names *slot-names*
       :residuals (eigenvalue-residual :hamiltonian hamiltonian
                                       :reference-energy E_ref)
       :update-specs (append
                      (schrodinger-step :hamiltonian hamiltonian :dt dt)
                      (list (cons "time" (sum time dt)))
{rampable_block})
       :channels (list creation quench phase-kick)))))
'''


def _Build_Argument_Parser() -> argparse.ArgumentParser:
    parser: argparse.ArgumentParser = argparse.ArgumentParser(
        prog='python -m fpqlt.compose',
        description='Render the Haldane-on-honeycomb-flake compose-physics Lisp source for a chosen depth.',
    )
    parser.add_argument('--depth', type=int, required=True,
                        help='Polar depth N. Lattice has 6 N^2 sites.')
    parser.add_argument('--out', type=Path, default=None,
                        help='Output path. If omitted, the rendered Lisp prints to stdout.')
    return parser


def main() -> None:
    parser: argparse.ArgumentParser = _Build_Argument_Parser()
    arguments: argparse.Namespace = parser.parse_args()
    polar_depth: int = int(arguments.depth)
    edges, coords = Run_Embed_Topology(polar_depth)
    rendered_text: str = Render_Problem(polar_depth, edges=edges, coords=coords)
    if arguments.out is None:
        print(rendered_text)
    else:
        output_path: Path = arguments.out
        output_path.write_text(rendered_text)


if __name__ == '__main__':
    main()
