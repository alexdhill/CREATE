/*
 * REQUIRED NOTICE: Copyright (c) 2020-2023, Regents of the University of California
 * All rights reserved. https://polyformproject.org/licenses/noncommercial/1.0.0
 *
 * This software was developed by the Daniel Kim lab at the University of California, Santa Cruz.
 * Authors: Roman E. Reggiardo, Vikas Peddu, Alex D. Hill
 *
 * The licensor grants you a copyright license for the software to do everything you might do with
 * the software that would otherwise infringe the licensor’s copyright in it for any permitted
 * purpose.
 *
 * As far as the law allows, the software comes as is, without any warranty or condition, and the
 * licensor will not be liable to you for any damages arising out of these terms or the use or
 * nature of the software, under any kind of legal claim.
 */


/*
 * Decoy genome for the short-read salmon index (--decoy_short).
 *
 * A transcriptome-only salmon index has no home for reads from intergenic
 * transcription or genomic DNA, so selective alignment places them on the most
 * similar target, which for short, flanked repeat loci (simple and
 * low-complexity repeats above all) is often a repeat. A genome decoy gives
 * those reads somewhere to go. Left as is, though, the genome also contains
 * every repeat element, and a decoy that matches a repeat target end to end
 * captures true repeat reads (on a chr22 simulation a plain genome decoy
 * discarded 37% of free-standing repeat fragments). So by default every
 * RepeatMasker element body is N-masked in the decoy; the +-flank sequence is
 * not masked, so the decoy and the flanked repeat target still differ.
 *
 * chr22 simulation (Dec 2026), relative to no decoy: free-standing subfamily
 * CCC 0.795 -> 0.837, invented signal 1.16% -> 0.76%, intergenic reads
 * 6.3% -> 1.7% of repeat-assigned mass, gene CCC 0.921 -> 0.934, free-standing
 * fragments kept 0.965 -> 0.937.
 *
 *   masked  genome with RepeatMasker element bodies replaced by N (default)
 *   genome  the unmasked genome (for comparison only)
 *
 * Input regions: the RepeatMasker BED from download_repeat_regions, or
 * assets/NULL (then the genome is used unmasked whatever the mode).
 */
process make_masked_decoy
{
    publishDir "${params.outdir}/", mode: 'copy', enabled: params.keep, overwrite: params.force
    container 'alexdhill/create:bedtools-2.31.0'
    conda projectDir+'/bin/conda/modules/bedtools.yaml'
    if (params.manage_resources)
    {
        cpus 4
        memory '16.GB'
    }
    input:
        tuple(
            path(reference),
            path(regions)
        )
    output:
        tuple(
            path("*_short_decoy.fa.gz"),
            path("*_short_decoys.txt")
        )
    shell:
        '''
            if [[ "!{params.log}" == "INFO" || "!{params.log}" == "DEBUG" ]]; then
                echo "Creating short-read decoy genome (!{params.decoy_short})..."
                echo "Reference: !{reference}"
                echo "Repeats: !{regions}"
            fi
            if [[ "!{params.log}" == "DEBUG" ]]; then
                set -x
            fi
            set -o pipefail

            version='!{params.version}'
            if [[ "!{params.genome}" == "T2T" ]]; then
                version='2'
            fi
            prefix="!{params.genome}v${version}"

            pigz -cdp !{task.cpus} !{reference} > genome
            awk '/^>/ {if (seqlen) print chr "\\t" seqlen; chr=substr($1,2); seqlen=0; next} {seqlen += length($0)} END {if (seqlen) print chr "\\t" seqlen}' genome \\
            > chrom_sizes.tsv

            if [[ "!{params.decoy_short}" == "masked" && "$(basename !{regions})" != "NULL" ]]; then
                # element bodies only (columns 1-3 of both the HG38 and T2T region
                # files), restricted to contigs present in the genome
                awk -F'\\t' -v OFS='\\t' 'NR==FNR {keep[$1]=1; next} ($1 in keep) && $2 ~ /^[0-9]+$/ {print $1, $2, $3}' \\
                    chrom_sizes.tsv !{regions} \\
                | sort -k1,1 -k2,2n \\
                > mask.bed
                bedtools maskfasta -fi genome -bed mask.bed -fo decoy.fa
                rm genome
                masked_bp=$(bedtools merge -i mask.bed | awk '{s+=$3-$2} END {print s+0}')
                total_bp=$(awk '{s+=$2} END {print s+0}' chrom_sizes.tsv)
                echo "Masked ${masked_bp} of ${total_bp} bp ($(wc -l < mask.bed) repeat elements) in the decoy"
            else
                mv genome decoy.fa
                echo "Decoy is the unmasked genome"
            fi

            grep '^>' decoy.fa | cut -d ' ' -f 1 | sed 's/^>//' > ${prefix}_short_decoys.txt
            pigz -cp !{task.cpus} decoy.fa > ${prefix}_short_decoy.fa.gz
        '''
}
