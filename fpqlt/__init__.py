'''FPQLT lattice research suite.

The public entry point is :py:func:`Compose`:

    >>> import fpqlt
    >>> lattice = fpqlt.Compose(depth=2)
    >>> lattice.Quench(J0=1.0, dt=1e-3)
    >>> lattice.Initialize(initial_amplitudes)
    >>> for _ in range(100):
    ...     lattice.Step()
    >>> energy = lattice.Energy()

The returned object is a :class:`HexagonalLatticeGraph` already bound
to a freshly registered ``compose-physics`` shared library carrying the
FPQLT C1 single-excitation Hamiltonian on the chosen depth.
'''

from __future__ import annotations

import os


if not os.environ.get('PYTHON_GIL') and 'free-threaded' in __import__('sys').version.lower():
    os.environ['PYTHON_GIL'] = '0'


import subprocess
import tempfile
from pathlib import Path

from .lattice import HexagonalLatticeGraph, Site, Edge
from .compose import Render_Problem, Run_Embed_Topology
from ._core import _Physics_Core  # pyright: ignore[reportPrivateUsage]


_DEFAULT_REGISTRY_ROOT: Path = Path('./registry')
_DEFAULT_COMPOSE_PHYSICS_PATH: Path = Path(
    '/home/javier/Desktop/Computational_Physics/n-Op/compose-physics'
)
_DEFAULT_C_FLAGS: str = '-O2 -fPIC -fno-fast-math -fno-associative-math'


def _Locate_Registry_Directory(registry_root: Path,
                               problem_name: str) -> Path:
    '''Return the most recently emitted registry directory for PROBLEM-NAME.

    ``compose-physics register`` emits a content-addressed subdirectory
    whose hash depends on the canonical IR. Two registrations of the
    same source produce the same hash, so the latest entry under
    ``registry_root`` whose ``manifest.sexp`` names the problem we
    asked for is the one we want.
    '''
    candidates: list[Path] = []
    if not registry_root.is_dir():
        raise FileNotFoundError(
            f'registry root {registry_root} does not exist after registration'
        )
    for child in registry_root.iterdir():
        if not child.is_dir():
            continue
        manifest_path: Path = child / 'manifest.sexp'
        if not manifest_path.is_file():
            continue
        manifest_text: str = manifest_path.read_text()
        if f'"{problem_name}"' in manifest_text:
            candidates.append(child)
    if not candidates:
        raise FileNotFoundError(
            f'no registry directory under {registry_root} contains a manifest naming {problem_name!r}'
        )
    candidates.sort(key=lambda directory: directory.stat().st_mtime, reverse=True)
    return candidates[0]


def _Run_Registration(lisp_source_path: Path,
                      registry_root: Path,
                      compose_physics_path: Path,
                      c_flags: str) -> None:
    '''Subprocess-invoke ``python -m compose_physics register`` for the rendered Lisp.'''
    registry_root.mkdir(parents=True, exist_ok=True)
    environment: dict[str, str] = dict(os.environ)
    environment.pop('PYTHON_GIL', None)
    existing_python_path: str = environment.get('PYTHONPATH', '')
    if existing_python_path:
        environment['PYTHONPATH'] = f'{compose_physics_path}:{existing_python_path}'
    else:
        environment['PYTHONPATH'] = str(compose_physics_path)
    completed = subprocess.run(
        [
            'python', '-m', 'compose_physics', 'register',
            str(lisp_source_path),
            '--registry-root', str(registry_root),
            '--source-dest', 'copy',
            '--c-flags', c_flags,
        ],
        cwd=compose_physics_path,
        env=environment,
        check=False,
        capture_output=True,
        text=True,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            'compose_physics register failed:\n'
            f'stdout:\n{completed.stdout}\n'
            f'stderr:\n{completed.stderr}'
        )


def Compose(
    depth: int,
    registry_root: Path = _DEFAULT_REGISTRY_ROOT,
    *,
    compose_physics_path: Path = _DEFAULT_COMPOSE_PHYSICS_PATH,
    c_flags: str = _DEFAULT_C_FLAGS,
) -> HexagonalLatticeGraph:
    '''Generate, register, and bind a fresh FPQLT-on-hex problem at the given depth.

    Steps:
      1. Construct :class:`HexagonalLatticeGraph` for ``depth``.
      2. Render the corresponding ``compose-physics`` Lisp source.
      3. Write the rendered Lisp to a temp file (kept around inside the
         registry's per-problem directory afterwards).
      4. Invoke ``compose-physics register`` to canonicalise, hash,
         emit chunked C, and build ``libfpqlt-d<depth>.so``.
      5. Locate the emitted directory.
      6. Build a :class:`_Physics_Core` from that directory.
      7. Bind the core to the lattice.
      8. Return the bound lattice.

    The returned :class:`_Physics_Core` initialises its state buffer to
    zeros; every parameter slot, channel input, and amplitude is therefore
    0 at bind time. The first consumer call (``Quench(J0=...)``,
    ``Initialize(...)``, etc.) routes through the channel mechanism.
    '''
    if depth <= 0:
        raise ValueError(f'depth must be a positive integer, got {depth}')

    edges, coords = Run_Embed_Topology(depth)
    lattice: HexagonalLatticeGraph = HexagonalLatticeGraph(depth, edges=edges, coords=coords)
    rendered_text: str = Render_Problem(depth, edges=edges, coords=coords)

    registry_root_resolved: Path = registry_root.resolve()
    with tempfile.NamedTemporaryFile(
        mode='w', suffix=f'-fpqlt-d{depth}.lisp', delete=False,
    ) as temporary_handle:
        temporary_handle.write(rendered_text)
        rendered_path: Path = Path(temporary_handle.name)

    try:
        _Run_Registration(
            lisp_source_path=rendered_path,
            registry_root=registry_root_resolved,
            compose_physics_path=compose_physics_path.resolve(),
            c_flags=c_flags,
        )
    finally:
        rendered_path.unlink(missing_ok=True)

    problem_name: str = f'fpqlt-d{depth}'
    registry_directory: Path = _Locate_Registry_Directory(
        registry_root_resolved, problem_name,
    )

    core: _Physics_Core = _Physics_Core(registry_directory)
    return lattice.Bind(core)


__all__: list[str] = ['Compose', 'HexagonalLatticeGraph', 'Site', 'Edge']
