from io import StringIO

import pytest

from gffutils import create_db
from gffutils.gffwriter import GFFWriter


@pytest.mark.parametrize("with_header", [False, True])
def test_gff_directives_precede_records(tmp_path, with_header):
    text = (
        "##gff-version 3\n##sequence-region chr1 1 100\n"
        "chr1\tfixture\tgene\t5\t10\t.\t+\t.\tID=gene1\n"
    )
    db = create_db(text, ":memory:", from_string=True)
    path = tmp_path / "test.gff3"
    writer = GFFWriter(path, with_header=with_header, directives=db.directives)
    writer.write_recs(db.all_features())
    writer.close()

    lines = path.read_text().splitlines()
    assert lines[:2] == text.splitlines()[:2]
    assert lines[-1] == text.splitlines()[-1]
    assert len(lines) == 3 + with_header
    if with_header:
        assert lines[2].startswith("#GFF3 file")
    restored = create_db(str(path), ":memory:")
    assert restored.directives == db.directives
    assert list(restored.all_features()) == list(db.all_features())


def test_write_without_directives_keeps_existing_output():
    stream = StringIO()
    writer = GFFWriter(stream, with_header=False)
    writer.write_rec("record")
    assert stream.getvalue() == "record\n"
    writer.close()



def test_write_directives_normalizes_optional_prefix_and_line_endings():
    stream = StringIO()
    writer = GFFWriter(
        stream, with_header=False,
        directives=["##gff-version 3\r\n", "sequence-region chr1 1 100"],
    )
    assert stream.getvalue() == "##gff-version 3\n##sequence-region chr1 1 100\n"
    writer.close()
