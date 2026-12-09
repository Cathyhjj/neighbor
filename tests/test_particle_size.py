"""Size-dependent coordination numbers of finite particles.

Run with ``python -m unittest discover -s tests -v`` from the repository root.
Reference values are closed-form results for fcc cuboctahedra and an
independent count of every lattice point inside the sphere.
"""

import contextlib
import io
from pathlib import Path
import unittest

import numpy as np
from ase import Atoms
from ase.build import bulk
from ase.io import read

from neighbor_core import ClusterNeighbor


ROOT = Path(__file__).resolve().parents[1]
PT = 3.9242


def make_cluster(atoms, boundary_mode="auto"):
    cluster = ClusterNeighbor(boundary_mode=boundary_mode)
    cluster.load_xyz(from_file=False, atom_object=atoms)
    return cluster


def first_shell_cn(cluster, symbol="Pt"):
    cluster.get_CN(symbol, symbol, printit=False)
    return cluster.CN_shells[f"{symbol}-{symbol}"][0]["average_CN"]


def cuboctahedron(shells, lattice=PT):
    """Closed-shell fcc cuboctahedron: 13, 55, 147, 309, 561 ... atoms."""
    span = range(-2 * shells, 2 * shells + 1)
    points = [(i, j, k) for i in span for j in span for k in span
              if (i + j + k) % 2 == 0 and max(abs(i), abs(j), abs(k)) <= shells
              and abs(i) + abs(j) + abs(k) <= 2 * shells]
    return Atoms(f"Pt{len(points)}", positions=np.array(points) * lattice / 2)


def sphere_center(atoms, diameter):
    """The documented center: mass center of the block of cells covering the diameter."""
    return atoms.repeat(np.ceil(diameter / atoms.cell.lengths()).astype(int)).get_center_of_mass()


def atoms_in_sphere(atoms, center, diameter):
    """Count lattice atoms in a sphere using far more images than needed."""
    cell = atoms.cell.array
    heights = 1 / np.linalg.norm(np.linalg.inv(cell), axis=0)
    reach = np.ceil(diameter / 2 / heights).astype(int) + 2
    origin = np.floor(center @ np.linalg.inv(cell)).astype(int)
    images = np.array(np.meshgrid(*[np.arange(o - r, o + r + 1) for o, r in zip(origin, reach)],
                                  indexing="ij")).reshape(3, -1).T @ cell
    positions = (atoms.positions[None] + images[:, None]).reshape(-1, 3)
    return int(np.sum(np.linalg.norm(positions - center, axis=1) <= diameter / 2))


class ParticleSizeTests(unittest.TestCase):
    def test_cuboctahedra_match_closed_form_average_cn(self):
        for shells, atoms, bonds in ((1, 13, 36), (2, 55, 216), (3, 147, 660), (4, 309, 1488), (5, 561, 2820)):
            with self.subTest(atoms=atoms):
                particle = cuboctahedron(shells)
                self.assertEqual(len(particle), atoms)
                self.assertAlmostEqual(first_shell_cn(make_cluster(particle)), 2 * bonds / atoms, places=12)

    def test_average_cn_rises_with_diameter_toward_bulk(self):
        values = []
        for diameter in (10, 20, 30, 50):
            cluster = make_cluster(bulk("Pt", "fcc", a=PT, cubic=True))
            cluster.expand_to_sphere(target_diameter=diameter, self_apply=True)
            values.append(first_shell_cn(cluster))
        self.assertEqual([round(value, 4) for value in values], [6.8571, 9.4348, 10.3448, 10.9925])
        self.assertTrue(all(low < high < 12 for low, high in zip(values, values[1:])))
        bulk_cluster = make_cluster(bulk("Pt", "fcc", a=PT, cubic=True))
        bulk_cluster.get_CN("Pt", "Pt", bond_range=6, printit=False)
        self.assertEqual([shell["average_CN"] for shell in bulk_cluster.CN_shells["Pt-Pt"]], [12, 6, 24, 12])

    def test_sphere_is_complete_for_any_cell_shape(self):
        skewed = Atoms("Cu", positions=[[0, 0, 0]], pbc=True,
                       cell=[[3, 0, 0], [0, 3, 0], [4 * np.cos(np.pi / 4), 0, 4 * np.sin(np.pi / 4)]])
        crystals = {
            "cubic fcc": bulk("Pt", "fcc", a=PT, cubic=True),
            "primitive fcc": bulk("Pt", "fcc", a=PT),
            "hcp": bulk("Co", "hcp", a=2.507, c=4.069),
            "skewed": skewed,
            "rhombohedral 30 degrees": Atoms("Cu", positions=[[0, 0, 0]], cell=[3, 3, 3, 30, 30, 30], pbc=True),
            "PtO2": read(ROOT / "structure_examples" / "PtO2.cif"),
        }
        for name, atoms in crystals.items():
            for diameter in (10, 20, 35):
                with self.subTest(crystal=name, diameter=diameter):
                    sphere = make_cluster(atoms.copy()).expand_to_sphere(target_diameter=diameter)
                    center = sphere_center(atoms, diameter)
                    self.assertEqual(len(sphere), atoms_in_sphere(atoms, center, diameter))
                    self.assertLessEqual(np.linalg.norm(sphere.positions - center, axis=1).max(), diameter / 2)

    def test_sphere_keeps_composition_order_and_source(self):
        cluster = make_cluster(read(ROOT / "structure_examples" / "PtO2.cif"))
        before = cluster.atoms.copy()
        sphere = cluster.expand_to_sphere(target_diameter=20)
        self.assertEqual(cluster.atoms, before)
        self.assertEqual(list(sphere.numbers), sorted(sphere.numbers))
        self.assertEqual(set(sphere.get_chemical_symbols()), {"Pt", "O"})

    def test_sphere_rejects_degenerate_cells(self):
        for cell in ([0, 0, 0], [3, 3, 0], [[3, 0, 0], [0, 3, 0], [3, 3, 0]]):
            with self.subTest(cell=cell), self.assertRaises(ValueError):
                make_cluster(Atoms("Cu", positions=[[0, 0, 0]], cell=cell)).expand_to_sphere(10)
        for diameter in (0, -1, np.inf, np.nan):
            with self.subTest(diameter=diameter), self.assertRaises(ValueError):
                make_cluster(bulk("Cu", "fcc", a=3.6)).expand_to_sphere(diameter)

    def test_cluster_size_matches_all_pairs_for_3d_flat_and_small_clusters(self):
        rng = np.random.default_rng(7)
        cases = {
            "sphere": make_cluster(bulk("Pt", "fcc", a=PT, cubic=True)).expand_to_sphere(20).positions,
            "random": rng.normal(size=(200, 3)) * 5,
            "flat": np.c_[rng.uniform(0, 30, size=(60, 2)), np.zeros(60)],
            "line": np.c_[np.arange(40.) * 2.5, np.zeros((40, 2))],
            "pair": np.array([[0., 0, 0], [0, 3, 4]]),
        }
        for name, positions in cases.items():
            with self.subTest(case=name):
                expected = max(np.linalg.norm(positions - point, axis=1).max() for point in positions)
                cluster = make_cluster(Atoms(f"Cu{len(positions)}", positions=positions))
                self.assertAlmostEqual(cluster.get_cluster_size(), expected, places=10)
        self.assertEqual(make_cluster(Atoms("Cu", positions=[[0, 0, 0]])).get_cluster_size(), 0)

    def test_bounding_box_measures_the_particle_not_its_source_cell(self):
        cluster = make_cluster(bulk("Pt", "fcc", a=PT, cubic=True))
        cluster.expand_to_sphere(target_diameter=20, self_apply=True)
        size = cluster.get_cluster_size_bounding_box()
        self.assertAlmostEqual(size, np.ptp(cluster.atoms.positions, axis=0).max(), places=12)
        self.assertLessEqual(size, 20)

    def test_default_shrink_strips_only_the_outermost_atoms(self):
        cluster = make_cluster(cuboctahedron(2))
        smaller = cluster.shrink_cluster_size()
        self.assertEqual(len(smaller), 43)  # the 12 corners are farthest from the center
        self.assertFalse(np.any(smaller.pbc))
        self.assertEqual(len(cluster.atoms), 55)
        for radius in (-1, np.nan, np.inf):
            with self.subTest(radius=radius), self.assertRaises(ValueError):
                cluster.shrink_cluster_size(new_radius=radius)

    def test_matplotlib_histogram_runs(self):
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        cluster = make_cluster(cuboctahedron(1))
        with contextlib.redirect_stdout(io.StringIO()):
            cluster.plot_hist()
        self.assertEqual(len(plt.gcf().axes[0].patches), 80)
        plt.close("all")


if __name__ == "__main__":
    unittest.main()
