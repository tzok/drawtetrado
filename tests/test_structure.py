import signal
import tempfile
import unittest
from contextlib import contextmanager
from pathlib import Path

from drawtetrado import structure
from drawtetrado.svg_painter import ConnFlow, ConnectionFlows


ROOT = Path(__file__).resolve().parents[1]
DATA = Path(__file__).resolve().parent / "data"


@contextmanager
def time_limit(seconds):
    """Fail instead of hanging if a regression brings back an infinite loop."""
    if not hasattr(signal, "SIGALRM"):
        yield
        return

    def handler(signum, frame):
        raise TimeoutError("test exceeded {} seconds".format(seconds))

    previous = signal.signal(signal.SIGALRM, handler)
    signal.setitimer(signal.ITIMER_REAL, seconds)
    try:
        yield
    finally:
        signal.setitimer(signal.ITIMER_REAL, 0)
        signal.signal(signal.SIGALRM, previous)


def complement(lw):
    return "cHW" if lw == "cWH" else "cWH"


def pair_lw(structure_obj, nt1, nt2):
    """Return the Leontis-Westhof label of nt1 -> nt2."""
    for pair in structure_obj.basePairs:
        lw = pair.get("lw")
        if lw not in ("cWH", "cHW"):
            continue
        if pair["nt1"] == nt1 and pair["nt2"] == nt2:
            return lw
        if pair["nt1"] == nt2 and pair["nt2"] == nt1:
            return complement(lw)
    return None


def cwh_cycle(structure_obj, tetrad):
    """Return one cyclic order of the tetrad in which every edge is cWH."""
    names = set(tetrad)
    adjacency = {}
    for pair in structure_obj.basePairs:
        lw = pair.get("lw")
        if lw not in ("cWH", "cHW"):
            continue
        nt1, nt2 = pair["nt1"], pair["nt2"]
        if nt1 not in names or nt2 not in names:
            continue
        if lw == "cWH":
            adjacency.setdefault(nt1, []).append(nt2)
        else:
            adjacency.setdefault(nt2, []).append(nt1)

    for start in names:
        order = [start]
        used = {start}
        while len(order) < 4:
            next_nodes = [name for name in adjacency.get(order[-1], []) if name not in used]
            if not next_nodes:
                break
            order.append(next_nodes[0])
            used.add(next_nodes[0])
        if len(order) == 4 and order[0] in adjacency.get(order[-1], []):
            return order
    raise AssertionError("no cWH cycle in {}".format(sorted(names)))


def rotations(sequence):
    return {
        tuple(sequence[index:] + sequence[:index]) for index in range(len(sequence))
    }


def position_pairing_type(quadruplex, structure_obj, tetrad):
    """Visual cWX label of the tetrad edges in increasing position order."""
    cycle = cwh_cycle(structure_obj, tetrad)
    forward = rotations(cycle)
    reverse = rotations(list(reversed(cycle)))

    if tuple(tetrad) in forward:
        return "cWH"
    if tuple(tetrad) in reverse:
        return "cHW"
    raise AssertionError("{} is not a base-pair cycle".format(tetrad))


def visual_pair_lw(quadruplex, structure_obj, tetrad, nt1, nt2):
    """Visual label of nt1 -> nt2 as drawn in the tetrad."""
    index_1 = tetrad.index(nt1)
    index_2 = tetrad.index(nt2)
    pairing = position_pairing_type(quadruplex, structure_obj, tetrad)

    if (index_2 - index_1) % 4 == 1:
        return pairing
    if (index_1 - index_2) % 4 == 1:
        return complement(pairing)
    raise AssertionError("{} and {} are not adjacent".format(nt1, nt2))


class TetradOrientationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.structure = structure.Structure().fromFile(str(DATA / "8taa.json"))

    def test_path_layout_follows_lw(self):
        quadruplex = structure.Quadruplex(self.structure, 0)
        for tetrad in quadruplex.tetrads:
            pairing = position_pairing_type(quadruplex, self.structure, tetrad)
            for index in range(4):
                nt1 = tetrad[index]
                nt2 = tetrad[(index + 1) % 4]
                self.assertEqual(pair_lw(self.structure, nt1, nt2), pairing)

    def test_same_rotations_share_alignment_group(self):
        quadruplex = structure.Quadruplex(self.structure, 0)
        self.assertEqual(quadruplex.GetSameRotations(), [0, 0, 0, 0])

    def test_path_assigns_five_prime_to_bottom_right(self):
        structure_obj = structure.Structure().fromFile(str(DATA / "9xnj.json"))
        quadruplex = structure.Quadruplex(structure_obj, 0)

        self.assertTrue(quadruplex.AssignPositionsFromPath())
        first_name = quadruplex.chains["X"]["first"]
        self.assertEqual(quadruplex.nucl_quad[first_name].position, 3)

    def test_optimize_does_not_change_path_positions(self):
        structure_obj = structure.Structure().fromFile(str(DATA / "9xnj.json"))
        quadruplex = structure.Quadruplex(structure_obj, 0)

        before = {
            name: nucl.position for name, nucl in quadruplex.nucl_quad.items()
        }
        quadruplex.Optimize()
        after = {
            name: nucl.position for name, nucl in quadruplex.nucl_quad.items()
        }

        self.assertEqual(before, after)

    def test_path_layout_preserves_lw_pairing(self):
        quadruplex = structure.Quadruplex(self.structure, 0)
        quadruplex.Optimize()

        for tetrad in quadruplex.tetrads:
            pairing = position_pairing_type(quadruplex, self.structure, tetrad)
            for index in range(4):
                nt1 = tetrad[index]
                nt2 = tetrad[(index + 1) % 4]
                self.assertEqual(pair_lw(self.structure, nt1, nt2), pairing)

        tetrad = next(
            tetrad
            for tetrad in quadruplex.tetrads
            if "A.DG21" in tetrad and "A.DG24" in tetrad
        )
        self.assertEqual(
            visual_pair_lw(quadruplex, self.structure, tetrad, "A.DG21", "A.DG24"),
            "cWH",
        )


class TractAlignmentTests(unittest.TestCase):
    def assert_continuous_tracts(self, fixture):
        structure_obj = structure.Structure().fromFile(str(DATA / fixture))
        quadruplex = structure.Quadruplex(structure_obj, 0)
        quadruplex.Optimize()
        tract_of = quadruplex.GetTractOf()

        for tract_index in range(4):
            positions = {}
            for name, (group, index) in tract_of.items():
                if group == 0 and index == tract_index:
                    positions[name] = quadruplex.nucl_quad[name].position

            self.assertGreater(len(positions), 1)
            self.assertEqual(
                len(set(positions.values())),
                1,
                msg="tract {} is not one column: {}".format(tract_index, positions),
            )

        return structure_obj, quadruplex

    def test_7ys7_tracts_are_columns(self):
        structure_obj, quadruplex = self.assert_continuous_tracts("7ys7.json")

        tract = structure_obj.tracts[0][0][0]
        self.assertEqual(tract, ["A.DG2", "A.DG1", "A.DG16"])
        column = quadruplex.nucl_quad[tract[0]].position
        for name in tract:
            self.assertEqual(quadruplex.nucl_quad[name].position, column)
        self.assertEqual(
            [quadruplex.nucl_quad[name].tetrade_no for name in tract],
            [0, 1, 2],
        )

    def test_8taa_tracts_are_columns(self):
        self.assert_continuous_tracts("8taa.json")

    def test_9xnj_tracts_are_columns(self):
        self.assert_continuous_tracts("9xnj.json")

    def test_9xnw_tracts_are_columns(self):
        self.assert_continuous_tracts("9xnw.json")

    def test_9xo8_tracts_are_columns(self):
        self.assert_continuous_tracts("9xo8.json")


class StrandPolarityTests(unittest.TestCase):
    def test_7ys7_polarities_are_parsed(self):
        structure_obj = structure.Structure().fromFile(str(DATA / "7ys7.json"))
        quadruplex = structure.Quadruplex(structure_obj, 0)

        expected = {
            "A.DG1": "plus",
            "A.DG2": "plus",
            "A.DG16": "plus",
            "A.DG9": "minus",
            "A.DG11": "minus",
            "A.DG17": "plus",
            "A.DG18": "minus",
            "A.DG12": "minus",
        }
        for name, polarity in expected.items():
            self.assertEqual(quadruplex.nucl_quad[name].strand_polarity, polarity)

    def test_ambiguous_polarity_is_none(self):
        structure_obj = structure.Structure().fromFile(str(DATA / "8taa.json"))
        quadruplex = structure.Quadruplex(structure_obj, 0)

        self.assertIsNone(quadruplex.nucl_quad["A.DG9"].strand_polarity)
        self.assertIsNone(quadruplex.nucl_quad["A.DG9"].GetStrandFlowOut())
        self.assertIsNone(quadruplex.nucl_quad["A.DG9"].GetStrandFlowIn())

    def test_flows_follow_strand_polarity(self):
        structure_obj = structure.Structure().fromFile(str(DATA / "7ys7.json"))
        quadruplex = structure.Quadruplex(structure_obj, 0)

        for nucl in quadruplex.nucl_quad.values():
            if nucl.strand_polarity == "plus":
                self.assertEqual(nucl.GetStrandFlowOut(), ConnFlow.UP)
                self.assertEqual(nucl.GetStrandFlowIn(), ConnFlow.DOWN)
            elif nucl.strand_polarity == "minus":
                self.assertEqual(nucl.GetStrandFlowOut(), ConnFlow.DOWN)
                self.assertEqual(nucl.GetStrandFlowIn(), ConnFlow.UP)

    def test_connection_uses_target_strand_flow(self):
        structure_obj = structure.Structure().fromFile(str(DATA / "7ys7.json"))
        quadruplex = structure.Quadruplex(structure_obj, 0)

        # plus -> plus: leave from the top, enter from the bottom
        flow_out, flow_in = ConnectionFlows(
            quadruplex.nucl_quad["A.DG16"],
            quadruplex.nucl_quad["A.DG17"],
        )
        self.assertEqual(flow_out, ConnFlow.UP)
        self.assertEqual(flow_in, ConnFlow.DOWN)

        # minus -> minus: leave from the bottom, enter from the top
        flow_out, flow_in = ConnectionFlows(
            quadruplex.nucl_quad["A.DG9"],
            quadruplex.nucl_quad["A.DG11"],
        )
        self.assertEqual(flow_out, ConnFlow.DOWN)
        self.assertEqual(flow_in, ConnFlow.UP)


class LegacyInputTests(unittest.TestCase):
    def test_legacy_input_without_lw_does_not_hang(self):
        structure_obj = structure.Structure().fromFile(str(ROOT / "examples" / "1myq.json"))
        with time_limit(10):
            quadruplex = structure.Quadruplex(structure_obj, 0)

        self.assertGreater(len(quadruplex.tetrads), 0)
        for tetrad in quadruplex.tetrads:
            self.assertEqual(len(tetrad), 4)


class DrawingTests(unittest.TestCase):
    def test_draw_8taa(self):
        from drawtetrado.main import DrawFromFile
        from drawtetrado.svg_painter import Config

        with tempfile.TemporaryDirectory() as tmp:
            prefix = str(Path(tmp) / "8taa")
            DrawFromFile(str(DATA / "8taa.json"), prefix, Config(1.0))

            svg_path = Path(prefix + "_0.svg")
            self.assertTrue(svg_path.exists())

            svg = svg_path.read_text()
            self.assertIn("A.DG21", svg)
            self.assertIn("A.DG24", svg)

    def test_draw_7ys7(self):
        from drawtetrado.main import DrawFromFile
        from drawtetrado.svg_painter import Config

        with tempfile.TemporaryDirectory() as tmp:
            prefix = str(Path(tmp) / "7ys7")
            DrawFromFile(str(DATA / "7ys7.json"), prefix, Config(1.0))

            svg_path = Path(prefix + "_0.svg")
            self.assertTrue(svg_path.exists())

            svg = svg_path.read_text()
            self.assertIn("A.DG17", svg)
            self.assertIn("A.DG11", svg)

    def test_draw_9xnj(self):
        from drawtetrado.main import DrawFromFile
        from drawtetrado.svg_painter import Config

        with tempfile.TemporaryDirectory() as tmp:
            prefix = str(Path(tmp) / "9xnj")
            DrawFromFile(str(DATA / "9xnj.json"), prefix, Config(1.0))

            svg_path = Path(prefix + "_0.svg")
            self.assertTrue(svg_path.exists())

            svg = svg_path.read_text()
            self.assertIn("X.DG3", svg)
            self.assertIn("X.DG21", svg)


if __name__ == "__main__":
    unittest.main()
