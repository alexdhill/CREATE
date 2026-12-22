profiles
{
    hpc
    {
        process
        {
            // Ref
            withName: "download_gencode_annotation"
            {
                queue = "short"
                time = '30m'
            }
            withName: "download_gencode_transcripts"
            {
                queue = "short"
                time = '30m'
            }
            withName: "download_reference"
            {
                queue = "short"
                time = '15m'
            }
            withName: "download_repeat_regions"
            {
                queue = "short"
                time = '15m'
            }

            withName: "download_repeat_annotation"
            {
                queue = "short"
                time = '45m'
            }
            withName: "make_repeat_transcripts.*"
            {
                queue = "short"
                time = '1h'
            }
            withName: "make_transcript_map"
            {
                queue = "medium"
                time = '3h'
            }

            withName: "make_complete_annotation.*"
            {
                queue = "short"
                time = '15m'
            }
            withName: "make_complete_transcripts.*"
            {
                queue = "short"
                time = '15m'
            }

            withName: "link_transcriptome"
            {
                queue = "medium"
                time = '90m'
            }

            withName: "star_index_genome"
            {
                queue = "long"
                time = '24h'
            }

            withName: "make_splintr_transcripts"
            {
                queue = "medium"
                time = '3h'
            }

            withName: "salmon_index"
            {
                queue = "medium"
                time = '6h'
            }
            // Short-read decoy (--decoy_short): building the decoy genome takes
            // minutes; the decoy-aware index is genome scale, like star_index_genome
            withName: "make_masked_decoy"
            {
                queue = "short"
                time = '1h'
            }
            withName: "salmon_index_decoy"
            {
                queue = "long"
                time = '24h'
            }

            withName: "minimap2_index"
            {
                queue = "short"
                time = '1h'
            }


            // Quant
            withName: "prefetch"
            {
                queue = "medium"
                time = '2h'
            }
            withName: "fasterq_dump_paired"
            {
                queue = "medium"
                time = '2h'
            }
            withName: "fasterq_dump_single"
            {
                queue = "medium"
                time = '2h'
            }

            withName: "count_reads_pe"
            {
                queue = "short"
                time = '1h'
            }
            withName: "count_reads_se"
            {
                queue = "short"
                time = '1h'
            }
            withName: "count_reads_np"
            {
                queue = "short"
                time = '1h'
            }

            withName: "minimap2_align_dcs"
            {
                queue = "short"
                time = '1h'
            }

            withName: "trim_reads_paired"
            {
                queue = "short"
                time = '1h'
            }
            withName: "trim_reads_single"
            {
                queue = "short"
                time = '1h'
            }
            withName: "trim_reads_nanopore"
            {
                queue = "medium"
                time = '6h'
            }

            withName: 'minimap2_align'
            {
                queue = 'medium'
                time = '12h'
            }
            withName: "alevin_align"
            {
               queue = 'medium'
               time = '12h'
            }
            withName: "alevin_collate"
            {
               queue = 'medium'
               time = '12h'
            }

            withName: "salmon_quant_paired"
            {
                queue = "medium"
                time = '6h'
            }
            withName: "salmon_quant_single"
            {
                queue = "medium"
                time = '6h'
            }
            withName: "oarfish_quant"
            {
                queue = "medium"
                time = '6h'
            }
            withName: 'alevin_quant'
            {
              queue = 'medium'
              time = '12h'
            }

            withName: "compile_quantifications"
            {
                queue = "medium"
                time = '3h'
            }

            // Report
            withName: "fastqc_report_paired"
            {
                queue = "short"
                time = '1h'
            }
            withName: "fastqc_report_single"
            {
                queue = "short"
                time = '1h'
            }
            withName: "nanoplot_report"
            {
                queue = "medium"
                time = '2h'
            }
            withName: "multiqc_report_short"
            {
                queue = "short"
                time = '1h'
            }
            withName: "multiqc_report_long"
            {
                queue = "short"
                time = '1h'
            }

            // Discover
            withName: "star_align_genome"
            {
                queue = "medium"
                time = '12h'
            }

            withName: "flair_junctions"
            {
                queue = "medium"
                time = '6h'
            }
            // withName: "flair_align"
            // {
            //     queue = "short"
            //     time = '1h'
            // }
            withName: "minimap2_align_genome"
            {
                queue = "medium"
                time = '12h'
            }
            withName: "flair_bed"
            {
                queue = "short"
                time = '1h'
            }
            withName: "flair_correct"
            {
                queue = "medium"
                time = '6h'
            }
            withName: "flair_collapse"
            {
                queue = "long"
                time = '24h'
            }
            withName: "correct_flair_annotation"
            {
                queue = "short"
                time = '30m'
            }
            withName: "correct_flair_transcripts"
            {
                queue = "short"
                time = '30m'
            }
            withName: "split_correct_bed"
            {
                queue = "medium"
                time = '6h'
            }
            withName: "make_novel_reference"
            {
                queue = "short"
                time = '1h'
            }
            withName: "salmon_index_novel"
            {
                queue = "medium"
                time = '6h'
            }
            withName: "minimap2_index_novel"
            {
                queue = "medium"
                time = '2h'
            }
            withName: "salmon_quant_novel"
            {
                queue = "medium"
                time = '6h'
            }
        }
    }
}
