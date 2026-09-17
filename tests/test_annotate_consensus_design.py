"""Metadata contract tests; no OpenMS installation or mass-spectrometry data needed."""

import sys
import tempfile
import unittest
from pathlib import Path
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python_scripts"))
from annotate_consensus_design import annotate_consensus


class ConsensusDesignTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.directory = Path(self.temp.name)
        self.source = self.directory / "input.consensusXML"
        self.design = self.directory / "design.tsv"
        self.output = self.directory / "annotated.consensusXML"
        self.rows = [(1, 1, "f1.mzML", 1, 1), (1, 1, "f1.mzML", 2, 2),
                     (1, 2, "f2.mzML", 1, 1), (1, 2, "f2.mzML", 2, 2),
                     (2, 1, "triplex.mzML", 1, 3), (2, 1, "triplex.mzML", 2, 4),
                     (2, 1, "triplex.mzML", 3, 5)]
        root = ET.Element("consensusXML", experiment_type="labeled_MS1")
        maps = ET.SubElement(root, "mapList", count="7")
        # Deliberately permute map order; file/channel identities must drive matching.
        for index, (_, _, filename, label, _) in enumerate(reversed(self.rows)):
            header = ET.SubElement(maps, "map", id=str(index), name=f"centroided/{filename}")
            ET.SubElement(header, "UserParam", type="int", name="channel_id", value=str(label - 1))
        features = ET.SubElement(root, "consensusElementList")
        feature = ET.SubElement(features, "consensusElement", id="e_42")
        ET.SubElement(feature, "centroid", rt="2.5", mz="600.0", it="123456.78")
        ET.SubElement(feature, "PeptideIdentification", score_type="q-value")
        ET.ElementTree(root).write(self.source)
        self.write_design()

    def write_design(self):
        self.design.write_text("Fraction_Group\tFraction\tSpectra_Filepath\tLabel\tSample\n" +
                               "".join("\t".join(map(str, row)) + "\n" for row in self.rows))

    def run_adapter(self):
        return annotate_consensus(self.source, self.design, self.output)

    def test_mixed_plex_preserves_data_and_is_idempotent(self):
        before = self.source.read_bytes()
        self.assertEqual(self.run_adapter(), 7)
        self.assertEqual(self.source.read_bytes(), before)
        original, annotated = ET.fromstring(before), ET.parse(self.output).getroot()
        self.assertEqual(ET.tostring(original.find("consensusElementList")),
                         ET.tostring(annotated.find("consensusElementList")))
        expected = {(filename, label): (group, fraction, sample)
                    for group, fraction, filename, label, sample in self.rows}
        for header in annotated.findall("mapList/map"):
            values = {p.get("name"): p.get("value") for p in header.findall("UserParam")}
            key = (Path(header.get("name")).name, int(values["channel_id"]) + 1)
            self.assertEqual(tuple(map(int, (values["fraction_group"], values["fraction"],
                                            values["sample_name"]))), expected[key])
        second = self.directory / "second.consensusXML"
        annotate_consensus(self.output, self.design, second)
        self.assertEqual(self.output.read_bytes(), second.read_bytes())

    def test_missing_design_channel_leaves_no_output(self):
        self.rows.pop()
        self.write_design()
        with self.assertRaisesRegex(ValueError, "No local-channel"):
            self.run_adapter()
        self.assertFalse(self.output.exists())

    def test_extra_design_run_is_rejected(self):
        self.rows.append((3, 1, "absent.mzML", 1, 6))
        self.write_design()
        with self.assertRaisesRegex(ValueError, "absent from consensus"):
            self.run_adapter()

    def test_duplicate_basename_is_rejected(self):
        self.rows[0] = (1, 1, "a/f1.mzML", 1, 1)
        self.rows[1] = (1, 1, "b/f1.mzML", 2, 2)
        self.write_design()
        with self.assertRaisesRegex(ValueError, "Ambiguous basename"):
            self.run_adapter()

    def test_sample_change_between_fractions_is_rejected(self):
        self.rows[2] = (1, 2, "f2.mzML", 1, 99)
        self.write_design()
        with self.assertRaisesRegex(ValueError, "Sample changes"):
            self.run_adapter()

    def test_global_duplex_labels_are_rejected(self):
        self.rows[1] = (1, 1, "f1.mzML", 3, 2)
        self.rows[3] = (1, 2, "f2.mzML", 3, 2)
        self.write_design()
        with self.assertRaisesRegex(ValueError, "local labels"):
            self.run_adapter()

    def test_conflicting_existing_metadata_is_rejected(self):
        tree = ET.parse(self.source)
        ET.SubElement(tree.find("mapList/map"), "UserParam", type="int", name="fraction", value="99")
        tree.write(self.source)
        with self.assertRaisesRegex(ValueError, "Conflicting fraction"):
            self.run_adapter()

    def test_in_place_write_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "separate file"):
            annotate_consensus(self.source, self.design, self.source)


if __name__ == "__main__":
    unittest.main()
