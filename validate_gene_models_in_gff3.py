#!/usr/bin/env python

"""
Copyright 2023 Joran Martijn.

The development of this and other bioinformatic tools in the Roger lab was funded by
Discovery grant RGPIN-2022-05430 from the Natural Sciences and Engineering Research Council of Canada
awarded to Andrew J. Roger.

This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public
License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later
version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied
warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.

You should have received a copy of the GNU General Public License along with this program.
If not, see <https://www.gnu.org/licenses/>.
"""

# standard modules
import argparse
import sys

# stuff you need to install
import gffutils
import sqlite3
from pyfaidx import Fasta
from Bio.Seq import Seq
import regex as re

# for type hinting
from gffutils.interface import FeatureDB
from gffutils.feature import Feature


# argument parser
parser = argparse.ArgumentParser(
            description=
        '''
        Do some common sense sanity checks on the gene models.

        Does the gene feature have any children features?
        Do gene coordinates match with mRNA & tRNA coordinates?
        Does the start coordinate of the first CDS/exon match with the gene start?
        Does the end coordinate of the last CDS/exon match with the gene end?
        Is the cumulative length of all exons a multiple of 3? 
        Does the translate CDS start with an M and end with a *?
        Are there any premature * in the CDS?

        Optionally print the CDS sequences in FASTA format.
        Genes with multiple CDSs/exons are merged and then translated into a single protein sequence.
        ''',
        formatter_class=argparse.RawTextHelpFormatter
        )
parser.add_argument(
        "-g", "--gff3",
        dest='gff3_file',
        type=str,
        required=True,
        help="Input GFF3 genome file")
parser.add_argument(
        "-f", "--fasta",
        dest='fasta_file',
        type=str,
        required=True,
        help="Input FASTA file")
parser.add_argument(
        "-b", "--blasto",
        dest='is_blastocystis',
        action='store_true',
        required=False,
        help="Toggles checking for T....TGTTTGTT motif")
parser.add_argument(
        "--print_proteins",
        action='store_true',
        help="Toggles printing of protein CDS sequences in FASTA format")
parser.add_argument(
        "--suppress_warnings",
        action='store_true',
        help="Suppress printing of genes that only have WARNING issues")
args = parser.parse_args()


def main(args) -> None:

    # load GFF3
    try:
        db: FeatureDB = gffutils.create_db(args.gff3_file, dbfn=':memory:', merge_strategy='create_unique')
    except sqlite3.IntegrityError:
        print( "Default loading strategy 'create_unique' failed,",
               "changing to custom id_spec function strategy",
              file=sys.stderr )
        db: FeatureDB = gffutils.create_db(args.gff3_file, dbfn=':memory:', id_spec=id_func)


    # load FASTA
    fasta: Fasta = Fasta(args.fasta_file)

    # container for ERRORs and WARNINGs
    issues: dict[str, list[ValueError]] = {}

    # iterate over each gene, and try to find any ERRORS/WARNINGS with them
    for gene in db.features_of_type('gene', order_by=('seqid', 'start')):
        # print()
        # print(gene.id)
        issues[gene.id]: list[ValueError] = []

        if gene.end < gene.start:
            issues[gene.id].append(
                ValueError( f"ERROR: The end of {gene.id} on {gene.seqid} at {gene.end} is smaller than the gene start at {gene.start}")
            )

        # check whether the gene has any children
        # e.g., 'tRNA' or 'mRNA' or 'CDS' features
        try:
            # child: Feature = next( db.children(gene) )
            next( db.children(gene) )
        except StopIteration:
            issues[gene.id].append(
                ValueError( f"WARNING: Gene {gene.id} on {gene.seqid} lacks children features!") 
            )

        # store all featuretypes of direct children associated with gene in memory
        gene_features: list[str] = [ child.featuretype for child in db.children(gene, level=1) ]
        # print(gene_features)


        # check if there are any RNA children gene features
        if all(rna not in gene_features for rna in ['mRNA', 'tRNA', 'rRNA']):
            warning_message = (
                f"WARNING: Gene {gene.id} on {gene.seqid} lacks RNA features! "
                "This in principle OK but doesn't represent biology very well"
            )
            issues[gene.id].append( ValueError( warning_message ) )

        # if no RNAs, are 'CDS' the only featuretype among children?
        if set(gene_features) == {'CDS'}:
            warning_message = (
                f"WARNING: Gene {gene.id} on {gene.seqid} has only CDS features! "
                "This in principle OK but doesn't represent biology very well"
            )
            issues[gene.id].append( ValueError( warning_message ) )


        # checks for tRNA genes
        if 'tRNA' in gene_features:

            # check if gene and tRNA coordinates match
            trna: Feature = next( db.children(gene, featuretype='tRNA') )
            if trna.start != gene.start:
                issues[gene.id].append( ValueError(f"ERROR: Gene {gene.id} on {gene.seqid} has tRNA feature but start coordinates do not match") )
            elif trna.end != gene.end:
                issues[gene.id].append( ValueError(f"ERROR: Gene {gene.id} on {gene.seqid} has tRNA feature but start coordinates do not match") )

            # check exon feature coordinates
            exon: Feature = next( db.children(gene, featuretype='exon') )
            if exon.start != gene.start:
                issues[gene.id].append( ValueError(f"ERROR: Gene {gene.id} on {gene.seqid} has exon feature but start coordinates do not match") )
            elif exon.end != gene.end:
                issues[gene.id].append( ValueError(f"ERROR: Gene {gene.id} on {gene.seqid} has exon feature but end coordinates do not match") )

            # move to next gene
            continue


        # checks for mRNA genes
        elif 'mRNA' in gene_features:

            # iterate over mRNAs/transcripts, in case there is more than one
            for mrna in db.children(gene, featuretype='mRNA', level=1):

                # are gene and mRNA/transcript features coordinates consistent?
                if mrna.start < gene.start:
                    issues[gene.id].append( ValueError(f"ERROR: mRNA {mrna.id} on contig {gene.seqid} starts before the start of its parent gene {gene.id}") )
                    continue
                elif mrna.end > gene.end:
                    issues[gene.id].append( ValueError(f"ERROR: mRNA {mrna.id} on contig {gene.seqid} ends after the end of its parent gene {gene.id}") )
                    continue

                mrna_features: list[str] = [ child.featuretype for child in db.children(mrna) ]
                exon_count, cds_count = mrna_features.count('exon'), mrna_features.count('CDS')

                # does the mRNA/transcript have any exons or CDSs?
                if exon_count == 0 and cds_count == 0:
                    issues[gene.id].append( ValueError(f"ERROR: mRNA {mrna.id} on contig {gene.seqid} does not have any exon and CDS features!") )
                    continue

                # is there an equal number of CDS and exon features?
                if exon_count > cds_count:
                    if {'three_prime_UTR', 'five_prime_UTR'} & set(mrna_features):
                        issues[gene.id].append( ValueError(f"WARNING: mRNA {mrna.id} on contig {gene.seqid} has more exon features ({exon_count}) than CDS features ({cds_count})") )
                        issues[gene.id].append( ValueError( "WARNING: This could be explained by introns in the UTRs, in which case there is no problem") )
                    else:
                        issues[gene.id].append( ValueError(f"ERROR: mRNA {mrna.id} on contig {gene.seqid} has more exon features ({cds_count}) than CDS features ({exon_count})") )
                    continue
                if exon_count < cds_count:
                    issues[gene.id].append( ValueError(f"ERROR: mRNA {mrna.id} on contig {gene.seqid} has more CDS features ({cds_count}) than exon features ({exon_count})") )
                    continue

                # exon and CDS boundaries should also be consistent with mRNA boundaries
                exons: list[Feature] = list( db.children(mrna, featuretype='exon', order_by='start') )
                cdss:  list[Feature] = list( db.children(mrna, featuretype='CDS', order_by='start') )

                # check whether all exons have sensible coordinates (start < end)
                # for exon in db.children(mrna, featuretype='exon', order_by='start'):
                for exon in exons:
                    if exon.end < exon.start:
                        issues[gene.id].append( ValueError(f"ERROR: The end of exon {exon.id} on {exon.seqid} at {exon.end} is smaller than to the exon start at {exon.start}") )

                possible_phases = [0,2,1]
                phase = 0
                ordered_cdss = cdss if mrna.strand == '+' else cdss[::-1]
                for i, cds in enumerate(ordered_cdss):
                    # print(f'{i=}, {cds.id=}, {type(cds.frame)}')
                    # check whether all CDSs have sensible coordinates (start < end)
                    if cds.end < cds.start:
                        issues[gene.id].append( ValueError(f"ERROR: The end of CDS {cds['ID'][0]} on {mrna.seqid} at {cds.end} is smaller than to the CDS start at {cds.start}") )
                    # check whether the phases are correct
                    if i == 0 and cds.frame != '0':
                        issues[gene.id].append( ValueError(f"ERROR: The phase of the first CDS {cds['ID'][0]} ({cds.start}-{cds.end}) of mRNA {mrna.id} on contig {mrna.seqid} is not 0!") )
                    elif cds.frame != str(phase):
                        issues[gene.id].append( ValueError(f"ERROR: The phase of CDS {cds['ID'][0]} ({cds.start}-{cds.end}) of mRNA {mrna.id} on contig {mrna.seqid} is {cds.frame} but should be {phase}!") )
                    # calculate what the phase of the next CDS should be
                    codon_remainder = ( len(cds) - phase ) % 3
                    phase = possible_phases[codon_remainder]

                # if gene does have at least one UTR feature
                if {'three_prime_UTR', 'five_prime_UTR'} & set(mrna_features):
                    ## exon boundaries should be WITHIN mRNA boundaries
                    if exons[0].start < mrna.start:
                        issues[gene.id].append( ValueError(f"ERROR: The start coordinate of exon {exons[0].id} ({exons[0].start}) on {gene.seqid} is before the start coordinate of parent mRNA {mrna.id} ({mrna.start})") )
                    if exons[-1].end > mrna.end:
                        issues[gene.id].append( ValueError(f"ERROR: The end coordinate of exon {exons[-1].id} ({exons[-1].end}) on {gene.seqid} is after the end coordinate of parent mRNA {mrna.id} ({mrna.end})") )
                    ## CDS boundaries should be WITHIN mRNA boundaries
                    if cdss[0].start < mrna.start:
                        issues[gene.id].append( ValueError(f"ERROR: The start coordinate of CDS {cdss[0].id} ({cdss[0].start}) on {gene.seqid} is before the start coordinate of parent mRNA {mrna.id} ({mrna.start})") )
                    if cdss[-1].end > mrna.end:
                        issues[gene.id].append( ValueError(f"ERROR: The end coordinate of CDS {cdss[-1].id} ({cdss[0].end}) on {gene.seqid} is after the end coordinate of parent mRNA {mrna.id} ({mrna.end})") )
                # but if it does NOT have UTR features,
                else:
                    ## exon boundaries should MATCH mRNA boundaries
                    if exons[0].start != mrna.start:
                        issues[gene.id].append( ValueError(f"ERROR: The start coordinate of exon {exons[0].id} ({exons[0].start}) on {gene.seqid} does not match the start coordinate of parent mRNA {mrna.id} ({mrna.start})") )
                    if exons[-1].end != mrna.end:
                        issues[gene.id].append( ValueError(f"ERROR: The end coordinate of exon {exons[-1].id} ({exons[-1].end}) on {gene.seqid} does not match the end coordinate of parent mRNA {mrna.id} ({mrna.end})") )
                    ## CDS boundaries should MATCH mRNA boundaries
                    if cdss[0].start != mrna.start:
                        issues[gene.id].append( ValueError(f"ERROR: The start coordinate of CDS {cdss[0].id} ({cdss[0].start}) on {gene.seqid} does not match the start coordinate of parent mRNA {mrna.id} ({mrna.start})") )
                    if cdss[-1].end != mrna.end:
                        issues[gene.id].append( ValueError(f"ERROR: The end coordinate of CDS {cdss[-1].id} ({cdss[0].end}) on {gene.seqid} does not match the end coordinate of parent mRNA {mrna.id} ({mrna.end})") )

                # do sanity checks of UNTRANSLATED CDS sequence of mRNA/transcript

                # store nt sequence in 'seq'
                seq: str = ''

                # if multiple CDS features,
                # how to merge them depends on strand
                # if + strand, the order is smallest-to-largest coordinate CDSs
                if gene.strand == '+':
                    for cds in db.children(mrna, featuretype='CDS', order_by='start'):
                        seq += cds.sequence(fasta)
                # if - strand, the order is largest-to-smallest coordinate CDSs
                # note: the nt sequence does not need to be revcomp'd,
                # this is probably taken care of by cds.sequence(fasta) ; the 'cds' object has strand information`
                elif gene.strand == '-':
                    for cds in db.children(mrna, featuretype='CDS', order_by='start', reverse=True):
                        seq += cds.sequence(fasta)

                contig_end: int = len(fasta[mrna.seqid])

                # the CDS nucleotide sequence should be a multiple of 3!
                if len(seq) % 3 != 0:

                    if mrna.end == contig_end and mrna.strand == '+':
                        issues[gene.id].append( ValueError(f"WARNING: The CDS nucleotide sequence length of {mrna.id} on {gene.seqid} is not a multiple of 3! Remainder: {len(seq) % 3}") )
                        issues[gene.id].append( ValueError("WARNING: This may be because the mRNA end is cutoff by the contig end") )

                    elif mrna.start == 1 and mrna.strand == '-':
                        issues[gene.id].append( ValueError(f"WARNING: The CDS nucleotide sequence length of {mrna.id} on {gene.seqid} is not a multiple of 3! Remainder: {len(seq) % 3}") )
                        issues[gene.id].append( ValueError("WARNING: This may be because the mRNA end is cutoff by the contig start") )

                    else:
                        issues[gene.id].append( ValueError(f"ERROR: The CDS nucleotide sequence length of {mrna.id} on {gene.seqid} is not a multiple of 3! Remainder: {len(seq) % 3}") )

                if 'N' in seq.upper():
                    issues[gene.id].append( ValueError( f"ERROR: The CDS nucleotide sequence of {mrna.id} on {gene.seqid} contains at least one N" ) )

                # do sanity checks of TRANSLATED CDS sequence of mRNA/transcript
                # translate into protein CDS
                seq_record: Seq = Seq(seq)
                translation: str = str( seq_record.translate() )

                if translation[0] != 'M':

                    if mrna.start == 1 and mrna.strand == '+':
                        issues[gene.id].append( ValueError(f"WARNING: The translation of {mrna.id} on {gene.seqid} does not start with a regular START codon"))
                        issues[gene.id].append( ValueError("WARNING: This may be because the mRNA end is cutoff by the contig start") )

                    elif mrna.end == contig_end and mrna.strand == '-':
                        issues[gene.id].append( ValueError(f"WARNING: The translation of {mrna.id} on {gene.seqid} does not start with a regular START codon"))
                        issues[gene.id].append( ValueError("WARNING: This may be because the mRNA end is cutoff by the contig end") )

                    # for any other organism, or for non-contig-end genes, just report the missing STOP codon
                    else:
                        issues[gene.id].append( ValueError(f"ERROR: The translation of {mrna.id} on {gene.seqid} does not start with a regular START codon!") )

                if translation[-1] != '*':

                    # if checking a blastocystis genome, we'd like to check for
                    # the STOP codon motif T....TGTTTGTT if it does not have a regular STOP codon
                    if args.is_blastocystis == True:
                        blasto_issue: ValueError = check_blasto_polyA_motif(mrna, args.fasta)
                        issues[gene.id].append(blasto_issue)

                    # it may lack a STOP codon because the mRNA/transcript start is cutoff
                    # by either the start of contig or the end of the contig
                    elif mrna.end == contig_end and mrna.strand == '+':
                        issues[gene.id].append( ValueError(f"WARNING: The translation of {mrna.id} on {gene.seqid} does not have a STOP codon"))
                        issues[gene.id].append( ValueError("WARNING: This may be because the mRNA end is cutoff by the contig end") )

                    elif mrna.start == 1 and mrna.strand == '-':
                        issues[gene.id].append( ValueError(f"WARNING: The translation of {mrna.id} on {gene.seqid} does not have a STOP codon"))
                        issues[gene.id].append( ValueError("WARNING: This may be because the mRNA end is cutoff by the contig start") )

                    # for any other organism, or for non-contig-end genes, just report the missing STOP codon
                    else:
                        issues[gene.id].append( ValueError(f"ERROR: The translation of {mrna.id} on {gene.seqid} does not end with a regular STOP codon") )

                # remove the trailing *
                cds_seq: str = translation.rstrip('*')

                # the CDS sequence should not have a * after stripping away the STOP codon's *
                if '*' in cds_seq:
                    issues[gene.id].append( ValueError(f"ERROR: The CDS sequence of {mrna.id} on {gene.seqid} contains at least one premature STOP codon!") )

                if args.print_proteins:
                    print(f'>{gene.id}__{mrna.id}')
                    # print cds, wrapping every 60 characters
                    for i in range(0, len(cds_seq), 60):
                        print(cds_seq[i:i+60])
                    print()

                # END OF TRANSCRIPT LEVEL LOOP


    # print issues if we have them
    if not args.print_proteins:
        no_issue: bool = True
        for gene, issue_list in issues.items():

            # don't report genes without any issues
            if len(issue_list) == 0:
                continue

            # if --suppress_warnings, don't report any genes with solely WARNINGs
            if args.suppress_warnings and all( str(x).startswith('WARNING') for x in issue_list ):
                continue

            # print all issues
            no_issue = False
            print()
            print(gene)
            for i in issue_list:
                print(f'\t{i}')
        if no_issue:
            print("Gene models in provided GFF3 passed all checks!", file=sys.stderr)


# custom function to ensure unique ID's in some cases
def id_func(f) -> str:
    '''
    If merge_strategy='create_unique' fails,
    use this function to create unique id's
    as a fallback strategy.

    Particularly useful for Liftoff-generated
    GFF3's, which like gffutils also appends
    _1 to identical feature IDs
    '''
    if f.featuretype in ['gene', 'mRNA']:
        return f.attributes['ID'][0]
    elif f.featuretype in ['exon', 'CDS']:
        return '-'.join( [f.attributes['ID'][0], f.seqid, str(f.start), str(f.end)] )


def check_blasto_polyA_motif(mrna: Feature, fasta: str) -> ValueError:

    # we need to extend gene coordinates to look for the motif
    if mrna.strand == '+':
        mrna.end += 12
    elif mrna.strand == '-':
        mrna.start -= 12

    # we only need to check the last bit of the gene for the motif
    motif_space_seq = mrna.sequence(fasta)[-15:].upper()
    # print(f'{gene.id = }', file=sys.stderr)
    # print(f'{gene.start = }, {gene.end = }', file=sys.stderr)
    # print(f'{motif_space_seq = }', file=sys.stderr)

    # gradually allow for more substitutions
    for i in range(0,5):
        # print(i)
        # if re.match(r'(T|TA|TG)[ACTG]{4}((?:TGTTTGTT){s<=1})', motif_space_seq):
        # pattern = re.compile(rf'(T|TA|TG)[ACTG]{{4}}((?:TGTTTGTT){{s<={i}}})')
        pattern = re.compile(rf'(T|TA|TG)[ACTG]{{3,5}}((?:TGTTTGTT){{s<={i}}})')
        # print(pattern.pattern)

        # if 0 or 1 or 2 substitutions found a match, we believe its a genuine motif
        if i <= 2 and pattern.search(motif_space_seq):
            return ValueError (
                f'WARNING: '
                f'{mrna.id} on {mrna.seqid} lacks a STOP codon '
                f'but has a T....TGTTTGTT motif, '
                f'distance of {i} substitutions'
            )
        # if 3 substitutions found a match, maybe check it manually
        elif i == 3 and pattern.search(motif_space_seq):
            return ValueError(
                f'WARNING: '
                f'{mrna.id} of {mrna.seqid} lacks a STOP codon '
                f'but has a T....TGTTTGTT motif, '
                f'distance of {i} substitutions'
            )
        elif i == 4:
            # if no matches were found even at 4 allowed substitutions, report no motif found
            return ValueError(
                f"ERROR: "
                f"The translation of {mrna.id} on {mrna.seqid} "
                f"does not end with a regular STOP codon "
                f"and does not have a T....TGTTTGTT motif!"
            )


if __name__ == '__main__':
    main(args)

