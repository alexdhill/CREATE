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
 * discarded 37% of free-standing repeat fragments). So the RepeatMasker element
 * bodies are taken out of the decoy (cut out, or N-masked); the +-flank sequence
 * stays, so the decoy and the flanked repeat target still differ.
 *
 * chr22 simulation (Dec 2026), relative to no decoy: free-standing subfamily
 * CCC 0.795 -> 0.837, invented signal 1.16% -> 0.76%, intergenic reads
 * 6.3% -> 1.7% of repeat-assigned mass, gene CCC 0.921 -> 0.934, free-standing
 * fragments kept 0.965 -> 0.937.
 *
 *   segments  (default) the genome cut into pieces at every merged
 *             RepeatMasker element of >= 100 nt and at every assembly gap (N
 *             run); shorter elements stay inside their piece, N-masked as in
 *             'masked'; pieces < 31 nt (salmon's k) are dropped; each piece is
 *             its own decoy sequence named decoy|chr:start-end. On the chr22
 *             simulation this reproduced 'masked' (subfamily CCC 0.8372 vs
 *             0.8374, free-standing capture 0.938 vs 0.937, gene CCC 0.9335
 *             both) with ~2% of its random fill; cutting at EVERY element
 *             instead lost precision on simple repeats (CCC 0.8318), because
 *             read pairs either side of a short element could no longer align
 *             to the decoy as a pair. Genome-wide: ~55 Mb of N fill instead
 *             of ~1.7 Gb.
 *   masked    genome with RepeatMasker element bodies replaced by N (the design
 *             validated first). Salmon replaces every N with a pseudo-random
 *             base, so genome-wide this adds ~1.7 Gb of random sequence (4.3e9
 *             distinct k-mers), which inflates index build and quant memory.
 *   genome    the unmasked genome (for comparison only)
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

            if [[ "!{params.decoy_short}" == "segments" && "$(basename !{regions})" != "NULL" ]]; then
                # element bodies (columns 1-3), restricted to contigs in the genome, merged
                awk -F'\\t' -v OFS='\\t' 'NR==FNR {keep[$1]=1; next} ($1 in keep) && $2 ~ /^[0-9]+$/ {print $1, $2, $3}' \\
                    chrom_sizes.tsv !{regions} \\
                | sort -k1,1 -k2,2n \\
                | bedtools merge -i stdin \\
                > merged.bed
                awk -F'\\t' '$3 - $2 >= 100' merged.bed > long.bed
                awk -F'\\t' '$3 - $2 <  100' merged.bed > short.bed
                # assembly gaps (N runs) of the unmasked genome, scanned line by
                # line; only lines holding an N are walked base by base
                awk -v OFS='\\t' '
                    function flush() { if (inN) { print chr, s, pos; inN = 0 } }
                    /^>/ { flush(); chr = substr($1, 2); pos = 0; next }
                    {
                        n = length($0)
                        if ($0 !~ /[Nn]/) { flush(); pos += n; next }
                        if ($0 ~ /^[Nn]+$/) { if (!inN) { s = pos; inN = 1 }; pos += n; next }
                        for (i = 1; i <= n; i++) {
                            c = substr($0, i, 1)
                            if (c == "N" || c == "n") { if (!inN) { s = pos + i - 1; inN = 1 } }
                            else if (inN) { print chr, s, pos + i - 1; inN = 0 }
                        }
                        pos += n
                    }
                    END { flush() }' genome \\
                > gaps.bed
                # short elements stay in their piece, N-masked as in 'masked'
                bedtools maskfasta -fi genome -bed short.bed -fo genome_masked
                rm genome
                # pieces are cut at long elements and gaps; < 31 nt (salmon's k) dropped
                cat long.bed gaps.bed | sort -k1,1 -k2,2n | bedtools merge -i stdin > drop.bed
                sort -k1,1 chrom_sizes.tsv > genome_order.tsv
                bedtools complement -i drop.bed -g genome_order.tsv \\
                | awk -F'\\t' '$3 - $2 >= 31' \\
                > keep.bed
                bedtools getfasta -fi genome_masked -bed keep.bed \\
                | awk '/^>/ {print ">decoy|" substr($0, 2); next} {print}' \\
                > decoy.fa
                rm genome_masked genome_masked.fai
                echo "Decoy: $(wc -l < keep.bed) pieces, $(awk '{s+=$3-$2} END {print s+0}' keep.bed) bp;" \\
                     "cut out $(awk '{s+=$3-$2} END {print s+0}' long.bed) bp of repeat elements >= 100 bp" \\
                     "and $(awk '{s+=$3-$2} END {print s+0}' gaps.bed) bp of gaps;" \\
                     "N-masked $(awk '{s+=$3-$2} END {print s+0}' short.bed) bp of shorter elements"
            elif [[ "!{params.decoy_short}" == "masked" && "$(basename !{regions})" != "NULL" ]]; then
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
