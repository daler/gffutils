import gffutils
import pytest


@pytest.mark.parametrize("always_return_list", [False, True])
def test_find_and_remove_orphans(tmp_path, monkeypatch, always_return_list):
    def feature(kind, start, end, attributes):
        return f"chr1\ttest\t{kind}\t{start}\t{end}\t.\t+\t.\t{attributes}"

    source = "\n".join([
        "##gff-version 3",
        feature("gene", 1, 40, "ID=parent"),
        feature("mRNA", 1, 39, "ID=valid;Parent=parent"),
        feature("mRNA", 5, 8, "ID=missing;Parent=absent"),
        feature("mRNA", 9, 12, "ID=shared;Parent=absent,parent"),
        feature("exon", 6, 7, "ID=child;Parent=missing"),
        feature("exon", 6, 7, "ID=also-shared;Parent=missing,valid"),
    ])
    db_path = tmp_path / "example.db"
    db = gffutils.create_db(source, str(db_path), from_string=True)
    monkeypatch.setattr(gffutils.constants, "always_return_list", always_return_list)

    assert [f.id for f in db.orphans()] == ["missing"]
    assert db.count_features_of_type() == 6
    assert db.remove_orphans() is db
    assert {f.id for f in db.all_features()} == {"parent", "valid", "shared", "also-shared"}
    assert [f.id for f in db.children("valid", level=1)] == ["also-shared"]
    assert list(db.orphans()) == []
    backup = gffutils.FeatureDB(str(db_path) + ".bak")
    assert backup.count_features_of_type() == 6
