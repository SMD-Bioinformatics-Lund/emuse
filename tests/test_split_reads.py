import gzip

import pandas as pd
import pysam
from pytest import approx, raises

from emuse.cli import main
from emuse.split_reads import assign_reads, file_label, read_assignment_probabilities

SEQ = "ACGT" * 10


class FakeTaxonomy:
    names = {"1280": "Staphylococcus aureus", "562": "Escherichia coli", "623": "Shigella flexneri",
             "1313": "Streptococcus pneumoniae"}

    def taxid_to_label(self, tax_id):
        return self.names.get(tax_id, tax_id)


def write_assignments(path):
    path.write_text(
        "\t562\t1280\t1313\n"
        "read1\t1.0\t\t\n"
        "read2\t\t0.97\t0.03\n"
        "read3\t\t0.45\t0.55\n"
        "read4\t0.34\t0.33\t0.33\n"
    )
    return path


def test_assign_reads(tmp_path):
    probabilities = read_assignment_probabilities(write_assignments(tmp_path / "assignments.tsv"))

    assignments = assign_reads(probabilities, 0.5, FakeTaxonomy()).set_index("read_id")

    assert assignments["file"].tolist() == ["562_escherichia_coli", "1280_staphylococcus_aureus",
                                            "1313_streptococcus_pneumoniae", "ambiguous"]
    assert pd.isna(assignments.loc["read1", "runner_up_tax_id"])
    assert assignments.loc["read3", ["runner_up_species", "runner_up_probability"]].tolist() == ["Staphylococcus aureus", approx(0.45)]


def test_split_reads_subcommand(tmp_path):
    reads = tmp_path / "reads.fastq.gz"
    with gzip.open(reads, "wt") as f:
        for name in ["read1", "read2", "read3", "read4", "read5"]:
            f.write(f"@{name} runid=abc\n{SEQ}\n+\n{'I' * len(SEQ)}\n")
    out_dir = tmp_path / "split"

    main(["split-reads", "-r", str(write_assignments(tmp_path / "assignments.tsv")), "-q", str(reads), "-o", str(out_dir)])

    summary = pd.read_csv(out_dir / "summary.tsv", sep="\t")
    assert summary.set_index("file")["reads"].to_dict() == {
        "562_escherichia_coli": 1, "1280_staphylococcus_aureus": 1, "1313_streptococcus_pneumoniae": 1,
        "ambiguous": 1, "unclassified": 1,
    }
    with pysam.FastxFile(str(out_dir / "unclassified.fastq.gz")) as unclassified:
        assert [read.name for read in unclassified] == ["read5"]
    assert (out_dir / "read_assignments.tsv").exists()



def test_split_reads_custom_taxonomy(tmp_path, caplog):
    assignments = tmp_path / "assignments.tsv"
    assignments.write_text("\t381\nread1\t1.0\nread2\t1.0\n")
    taxonomy = tmp_path / "taxonomy.tsv"
    taxonomy.write_text("tax_id\tspecies\n381\tAspergillus_flavus\n")
    reads = tmp_path / "reads.fasta"
    reads.write_text(f">read1\n{SEQ}\n>read1\n{SEQ}\n")

    main(["split-reads", "-r", str(assignments), "-q", str(reads), "-o", str(tmp_path / "split"), "-t", str(taxonomy)])

    assert (tmp_path / "split" / "381_aspergillus_flavus.fasta.gz").exists()
    assert "1 reads in the read-assignment file were not found" in caplog.text


def test_file_label_rejects_path_separator():
    with raises(ValueError):
        file_label("SH1/08FU", "Aspergillus flavus")
