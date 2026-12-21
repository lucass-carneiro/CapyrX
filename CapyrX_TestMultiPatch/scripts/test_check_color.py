import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import check_color as c


class ColorChecks(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.field = Path(tmp.name) / "field.tsv"
        self.coords = Path(tmp.name) / "coords.tsv"

    def write_row(self, i, xyz, value):
        prefix = f"0\t0\t1\t0\t0\t{i}\t1\t2\t0\t0\t0\t"
        self.coords.write_text(prefix + "\t".join(map(str, xyz)) + "\n")
        self.field.write_text(prefix + str(value) + "\n")

    def test_slaved_interior(self):
        for marker in (10, 11, 20, 30, 40, 0):
            with self.subTest(marker=marker):
                self.write_row(1, (0.9, 0, 0), marker)
                report = c.Report()
                c.process_file(self.field, self.coords, 1, 3, 8, 8, report, slave_overlap=True)
                self.assertEqual(report.slaved, 1)
                self.assertEqual(report.passed, int(marker == 10))
                self.assertEqual(bool(report.by_kind), marker != 10)

    def test_unslaved_interior(self):
        self.write_row(1, (0.9, 0, 0), 10)
        report = c.Report()
        c.process_file(self.field, self.coords, 1, 3, 8, 8, report)
        self.assertEqual(report.slaved, 0)
        self.assertEqual(report.passed, 0)
        self.assertTrue(report.by_kind)

    def test_llama_face_owners(self):
        # Both directions of a fused versus unfused comparison at the inner sphere.
        for xyz, allowed in [
            ((0.18727126618284587, -0.2802712561509098, -0.9414762322214325),
             {c.CARTESIAN, c.MINUS_Z}),
            ((0.19494359482964704, -0.03877669195306595, -0.9800476330240645),
             {c.CARTESIAN, c.MINUS_Z}),
            ((0, 0, -1.0), {c.MINUS_Z}),
            ((0, 0, -0.9999999999999999), {c.CARTESIAN}),
            ((0, 0, -1.0000000000000002), {c.MINUS_Z}),
        ]:
            for owner in range(-1, 7):
                with self.subTest(xyz=xyz, owner=owner):
                    self.write_row(-1, xyz, 1 + owner)
                    report = c.Report()
                    c.process_file_owner(self.field, self.coords, 1, 3, 8, 8,
                                         (8, 8, 8), report, spherical=True)
                    self.assertEqual(report.passed, int(owner in allowed))
                    self.assertEqual(bool(report.by_kind), owner not in allowed)


if __name__ == "__main__":
    unittest.main()
