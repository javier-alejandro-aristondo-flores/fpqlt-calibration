"""Cross-language validation of embed-topology K scripts.

Each topology script is invoked via subprocess at a few orders. Stdout is
parsed into EDGES + COORDS sections and validated for structural
invariants. Counts are spot-checked against the formulas documented in
the README and the script source.

Run with:

    python3 tests/test_topology_outputs.py
or
    python3 -m unittest discover tests/

No third-party dependencies; standard library only.
"""

from __future__ import annotations

import math
import os
import shutil
import subprocess
import sys
import unittest
from typing import Iterable, List, Optional, Tuple


# ---------------------------------------------------------------------------
# Locate the embed-topology root and K runtime
# ---------------------------------------------------------------------------

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
EMBED_TOPOLOGY_ROOT = os.path.dirname(THIS_DIR)
TOPOLOGIES_DIR = os.path.join(EMBED_TOPOLOGY_ROOT, "topologies")


def find_k_runtime() -> Optional[List[str]]:
    """Return the K runtime invocation as a list of args, or None.

    Tries common K binary names. Returns the first that exists on PATH.
    """
    for name in ("k", "ngn-k", "kona", "ok"):
        path = shutil.which(name)
        if path:
            return [path]
    return None


K_CMD = find_k_runtime()


# ---------------------------------------------------------------------------
# Output parser
# ---------------------------------------------------------------------------

class ParseError(AssertionError):
    """Structured parse failure used by assertions in tests."""


def parse_emit_output(text: str) -> Tuple[List[Tuple[int, int]],
                                          List[Tuple[float, float]]]:
    """Parse an embed-topology stdout payload.

    Expected layout:

        EDGES
        i j
        ...
        COORDS
        x y
        ...

    Returns (edges, coords). Raises ParseError on malformed input.
    """
    lines = text.splitlines()
    # Trim a trailing blank line if present.
    while lines and lines[-1] == "":
        lines.pop()

    if not lines:
        raise ParseError("empty output")
    if lines[0] != "EDGES":
        raise ParseError(
            f"first line must be 'EDGES', got {lines[0]!r}")

    try:
        coords_idx = lines.index("COORDS")
    except ValueError as exc:
        raise ParseError("missing 'COORDS' header") from exc

    edge_lines = lines[1:coords_idx]
    coord_lines = lines[coords_idx + 1:]

    edges: List[Tuple[int, int]] = []
    for n, raw in enumerate(edge_lines, start=1):
        toks = raw.split()
        if len(toks) != 2:
            raise ParseError(
                f"EDGES row {n}: expected 2 tokens, got {raw!r}")
        try:
            i, j = int(toks[0]), int(toks[1])
        except ValueError as exc:
            raise ParseError(
                f"EDGES row {n}: non-integer token in {raw!r}") from exc
        edges.append((i, j))

    coords: List[Tuple[float, float]] = []
    for n, raw in enumerate(coord_lines, start=1):
        toks = raw.split()
        if len(toks) != 2:
            raise ParseError(
                f"COORDS row {n}: expected 2 tokens, got {raw!r}")
        try:
            x, y = float(toks[0]), float(toks[1])
        except ValueError as exc:
            raise ParseError(
                f"COORDS row {n}: non-float token in {raw!r}") from exc
        coords.append((x, y))

    return edges, coords


# ---------------------------------------------------------------------------
# Subprocess driver
# ---------------------------------------------------------------------------

def run_topology(script: str, args: Iterable[str] = ()) -> str:
    """Run a topology script via the K runtime, returning stdout.

    Working directory is set to EMBED_TOPOLOGY_ROOT so the in-script
    `../core.k` dot-eval resolves.
    """
    if K_CMD is None:
        raise unittest.SkipTest("no K runtime found on PATH")
    script_path = os.path.relpath(script, EMBED_TOPOLOGY_ROOT)
    cmd = list(K_CMD) + [script_path] + list(args)
    proc = subprocess.run(
        cmd,
        cwd=EMBED_TOPOLOGY_ROOT,
        capture_output=True,
        text=True,
        timeout=30,
        check=False,
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"{cmd!r} exited {proc.returncode}\n"
            f"stdout:\n{proc.stdout}\nstderr:\n{proc.stderr}")
    return proc.stdout


# ---------------------------------------------------------------------------
# Shared structural assertions
# ---------------------------------------------------------------------------

def assert_structure_valid(test: unittest.TestCase,
                           edges: List[Tuple[int, int]],
                           coords: List[Tuple[float, float]],
                           label: str,
                           tol: float = 1e-9) -> None:
    n_vertices = len(coords)

    # COORDS validity: finite floats, no duplicates within tolerance.
    for k, (x, y) in enumerate(coords):
        test.assertTrue(
            math.isfinite(x) and math.isfinite(y),
            f"{label}: COORDS row {k} has non-finite value: {(x, y)!r}")

    for a in range(n_vertices):
        xa, ya = coords[a]
        for b in range(a + 1, n_vertices):
            xb, yb = coords[b]
            test.assertFalse(
                abs(xa - xb) < tol and abs(ya - yb) < tol,
                f"{label}: duplicate coordinates at indices {a}, {b}: "
                f"{coords[a]!r} ~ {coords[b]!r}")

    # EDGES validity: low<high, valid endpoints, sorted, unique.
    seen: set[tuple[int, int]] = set()
    for k, (i, j) in enumerate(edges):
        test.assertLess(
            i, j,
            f"{label}: EDGES row {k} not in low<high form: {(i, j)!r}")
        test.assertGreaterEqual(
            i, 0,
            f"{label}: EDGES row {k} has negative endpoint: {(i, j)!r}")
        test.assertLess(
            j, n_vertices,
            f"{label}: EDGES row {k} endpoint {j} >= N_vertices "
            f"{n_vertices}")
        test.assertNotIn(
            (i, j), seen,
            f"{label}: duplicate edge {(i, j)!r}")
        seen.add((i, j))

    # Lex sort check.
    test.assertEqual(
        edges, sorted(edges),
        f"{label}: edges are not sorted lexicographically")


# ---------------------------------------------------------------------------
# Per-topology tests
# ---------------------------------------------------------------------------

class TopologyTestBase(unittest.TestCase):
    """Common setup: skip the entire class if no K runtime."""

    @classmethod
    def setUpClass(cls) -> None:
        if K_CMD is None:
            raise unittest.SkipTest("no K runtime (k, ngn-k, kona) on PATH")


class TestChain(TopologyTestBase):
    """chain N: N vertices on a line, N-1 edges, x = 0..N-1, y = 0."""

    SCRIPT = os.path.join(TOPOLOGIES_DIR, "chain.k")

    def _run(self, n: int) -> Tuple[List[Tuple[int, int]],
                                    List[Tuple[float, float]]]:
        out = run_topology(self.SCRIPT, [str(n)])
        return parse_emit_output(out)

    def test_chain_orders(self) -> None:
        if not os.path.exists(self.SCRIPT):
            self.skipTest(f"missing script: {self.SCRIPT}")
        for n in (1, 2, 3, 5):
            with self.subTest(order=n):
                edges, coords = self._run(n)
                label = f"chain N={n}"
                assert_structure_valid(self, edges, coords, label)
                self.assertEqual(
                    len(coords), n,
                    f"{label}: expected {n} vertices, got {len(coords)}")
                # chain has N-1 edges (or 0 when N==1, by max(0, N-1)).
                self.assertEqual(
                    len(edges), max(0, n - 1),
                    f"{label}: expected {max(0, n - 1)} edges, "
                    f"got {len(edges)}")
                # Edges should be (0,1), (1,2), ..., (n-2,n-1).
                expected_edges = [(i, i + 1) for i in range(n - 1)]
                self.assertEqual(
                    edges, expected_edges,
                    f"{label}: chain edges differ from expected linear chain")
                # Coords should be (i, 0).
                for i, (x, y) in enumerate(coords):
                    self.assertAlmostEqual(x, float(i), places=9)
                    self.assertAlmostEqual(y, 0.0, places=9)


class TestSquare(TopologyTestBase):
    """square L: L*L vertices, 2*L*(L-1) edges (NN on a grid)."""

    SCRIPT = os.path.join(TOPOLOGIES_DIR, "square.k")

    def _run(self, L: int) -> Tuple[List[Tuple[int, int]],
                                    List[Tuple[float, float]]]:
        out = run_topology(self.SCRIPT, [str(L)])
        return parse_emit_output(out)

    def test_square_orders(self) -> None:
        if not os.path.exists(self.SCRIPT):
            self.skipTest(f"missing script: {self.SCRIPT}")
        for L in (1, 2, 3):
            with self.subTest(order=L):
                edges, coords = self._run(L)
                label = f"square L={L}"
                assert_structure_valid(self, edges, coords, label)
                self.assertEqual(
                    len(coords), L * L,
                    f"{label}: expected {L*L} vertices, got {len(coords)}")
                expected_edges = 2 * L * (L - 1)
                self.assertEqual(
                    len(edges), expected_edges,
                    f"{label}: expected {expected_edges} edges, "
                    f"got {len(edges)}")
                # All edges should be unit-length grid edges.
                for i, j in edges:
                    xi, yi = coords[i]
                    xj, yj = coords[j]
                    d2 = (xi - xj) ** 2 + (yi - yj) ** 2
                    self.assertAlmostEqual(
                        d2, 1.0, places=6,
                        msg=f"{label}: edge ({i},{j}) length^2 != 1: {d2}")


class TestHaldane(TopologyTestBase):
    """haldane order=1: 6 vertices in a hexagon, 6 NN + 6 NNN = 12 edges."""

    SCRIPT = os.path.join(TOPOLOGIES_DIR, "haldane.k")

    def test_haldane_order1(self) -> None:
        if not os.path.exists(self.SCRIPT):
            self.skipTest(f"missing script: {self.SCRIPT}")
        out = run_topology(self.SCRIPT, ["1"])
        edges, coords = parse_emit_output(out)
        label = "haldane order=1"
        assert_structure_valid(self, edges, coords, label)
        self.assertEqual(len(coords), 6,
                         f"{label}: expected 6 vertices")
        self.assertEqual(len(edges), 12,
                         f"{label}: expected 12 edges (6 NN + 6 NNN)")
        # All 6 vertices should sit on the unit circle.
        for k, (x, y) in enumerate(coords):
            r = math.hypot(x, y)
            self.assertAlmostEqual(
                r, 1.0, places=6,
                msg=f"{label}: vertex {k} not on unit circle: r={r}")


class TestTest4Cycle(TopologyTestBase):
    """test4cycle: hard-wired 4 vertices, 4 edges, single cycle."""

    SCRIPT = os.path.join(TOPOLOGIES_DIR, "test4cycle.k")

    def test_test4cycle(self) -> None:
        if not os.path.exists(self.SCRIPT):
            self.skipTest(f"missing script: {self.SCRIPT}")
        # Script takes no order argument.
        out = run_topology(self.SCRIPT)
        edges, coords = parse_emit_output(out)
        label = "test4cycle"
        assert_structure_valid(self, edges, coords, label)
        self.assertEqual(len(coords), 4, f"{label}: expected 4 vertices")
        self.assertEqual(len(edges), 4, f"{label}: expected 4 edges")
        # Each vertex must have degree 2 (single cycle property).
        deg = [0] * 4
        for i, j in edges:
            deg[i] += 1
            deg[j] += 1
        self.assertEqual(
            deg, [2, 2, 2, 2],
            f"{label}: vertex degrees {deg} != [2,2,2,2] (not a 4-cycle)")


class TestKagome(TopologyTestBase):
    """kagome N: 3 N^2 corner-sharing-triangle sites.

    The script may not yet exist; this test skips gracefully if absent.
    Edge-count formula is conservatively skipped because the convention
    can vary; only the structural invariants are enforced.
    """

    SCRIPT = os.path.join(TOPOLOGIES_DIR, "kagome.k")

    def test_kagome_orders(self) -> None:
        if not os.path.exists(self.SCRIPT):
            self.skipTest(f"kagome.k not present (optional script)")
        for n in (1, 2, 3):
            with self.subTest(order=n):
                out = run_topology(self.SCRIPT, [str(n)])
                edges, coords = parse_emit_output(out)
                label = f"kagome N={n}"
                assert_structure_valid(self, edges, coords, label)
                # Expected vertex count from README: 3 N^2.
                self.assertEqual(
                    len(coords), 3 * n * n,
                    f"{label}: expected {3*n*n} vertices, "
                    f"got {len(coords)}")


# ---------------------------------------------------------------------------
# Self-test for the parser
# ---------------------------------------------------------------------------

class TestParser(unittest.TestCase):
    """Parser-only tests; do not require the K runtime."""

    def test_parses_canonical(self) -> None:
        out = "EDGES\n0 1\n1 2\nCOORDS\n0.0 0.0\n1.0 0.0\n2.0 0.0\n"
        edges, coords = parse_emit_output(out)
        self.assertEqual(edges, [(0, 1), (1, 2)])
        self.assertEqual(coords, [(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)])

    def test_parses_empty_edges(self) -> None:
        out = "EDGES\nCOORDS\n0.0 0.0\n"
        edges, coords = parse_emit_output(out)
        self.assertEqual(edges, [])
        self.assertEqual(coords, [(0.0, 0.0)])

    def test_rejects_missing_coords(self) -> None:
        with self.assertRaises(ParseError):
            parse_emit_output("EDGES\n0 1\n")

    def test_rejects_bad_header(self) -> None:
        with self.assertRaises(ParseError):
            parse_emit_output("HELLO\n0 1\nCOORDS\n0.0 0.0\n")

    def test_rejects_malformed_row(self) -> None:
        with self.assertRaises(ParseError):
            parse_emit_output("EDGES\n0 1 2\nCOORDS\n0.0 0.0\n")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def main() -> int:
    print(f"embed-topology root: {EMBED_TOPOLOGY_ROOT}")
    print(f"K runtime: {K_CMD}")
    print()
    runner = unittest.TextTestRunner(verbosity=2)
    loader = unittest.TestLoader()
    suite = loader.loadTestsFromModule(sys.modules[__name__])
    result = runner.run(suite)
    return 0 if result.wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main())
