import sys
from pathlib import Path
import tempfile
from pyexpat import features

import gffutils

def phase_adder(file_path: str):
    tmp =  tempfile.NamedTemporaryFile(suffix=".db", delete=False)
    tmp_path = tmp.name
    tmp.close()

    # I stole this from Joran :p
    def id_func(feature: gffutils.Feature) -> str:
        """
        If merge_strategy='create_unique' fails,
        use this function to create unique id's
        as a fallback strategy.

        Particularly useful for Liftoff-generated
        GFF3's, which like gffutils also appends
        _1 to identical feature IDs
        """
        if feature.featuretype in ["exon", "CDS"]:
            # THOUGHT: this is not the best solution if the same file is to be used again in the future
            return "-".join([feature.attributes["ID"][0], feature.seqid, str(feature.start), str(feature.end)])
        else:
            return feature.attributes["ID"][0]

    db = gffutils.create_db(
        data=file_path,
        dbfn=tmp_path,
        keep_order=True,
        id_spec=id_func,
        merge_strategy="create_unique",
        sort_attribute_values=True,
    )

    # adding phases
    cdss = []

    for mrna in db.all_features(featuretype="mRNA"):
        cds_phase = 0

        # TODO: also do this for exons
        # TODO: make sure parent-children relations exist
        # TODO: negative strand? Last exon goes first in children()
        children = list(db.children(mrna, featuretype="CDS", order_by="start"))
        for cds in children if mrna.strand == "+" else children[::-1]:
            cds.frame = cds_phase
            cdss.append(cds)
            cds_phase = ((len(cds) - cds_phase) + (len(cds) - cds_phase) % 3) % 3

    db.delete(db.all_features(featuretype="CDS"))
    db.update(
        cdss,
        id_spec=id_func,
        disable_infer_genes=True,
        disable_infer_transcripts=True
    )

    for cds in db.all_features(featuretype="CDS"):
        db.add_relation(db[cds.attributes["Parent"][0]], cds, 2)

    new_file_path = f"./{Path(file_path).stem}_phase.gff3"

    with open(new_file_path, "w") as out:
        out.write("##gff-version 3\n")

        for feature in db.all_features():
            out.write(f"{str(feature)}\n")

    print(f"Updated file can be found at {Path(new_file_path).resolve()}!")

if __name__ == '__main__':
    sys.argv = [
        "phase_adder.py",
        "ST7H_gene_predictions_RevEditViraltag.gff3"
    ]

    if len(sys.argv) > 1:
        phase_adder(sys.argv[1])
    else:
        exit("Provide a gff3 file name!\nExiting...")
