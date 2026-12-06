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
 * Decoy-aware salmon index for short reads (--decoy_short masked|genome).
 * Same index name as salmon_index, so salmon_quant_* find it unchanged; reads
 * whose best placement is in the decoy are reported unmapped (flag 'd' in
 * --writeUnmappedNames output).
 */
process salmon_index_decoy
{
    publishDir "${params.outdir}/", mode: 'copy', overwrite: params.force
    container 'alexdhill/create:salmon-1.10.1'
    conda projectDir+'/bin/conda/modules/salmon.yaml'
    if (params.manage_resources)
    {
        cpus 16
        memory '64.GB'
    }
    input:
        tuple(
            path(transcripts),
            path(decoy),
            path(decoy_names),
            val(prefix),
        )
    output:
        path("*.sidx")
    shell:
        '''
            if [[ "!{params.log}" == "INFO" || "!{params.log}" == "DEBUG" ]]; then
                echo "Creating decoy-aware salmon index"
                echo "Transcripts: !{transcripts}"
                echo "Decoy: !{decoy} (!{params.decoy_short})"
            fi
            version="!{params.version}"
            if [[ "!{params.genome}" == "T2T" ]]; then
                version="2"
            fi
            if [[ "!{params.log}" == "DEBUG" ]]; then
                set -x
            fi
            set -o pipefail

            # decoy sequences must come after every target in the gentrome
            pigz -cdp !{task.cpus} !{transcripts} > gentrome
            pigz -cdp !{task.cpus} !{decoy} >> gentrome
            salmon index -t gentrome \\
                -d !{decoy_names} \\
                -p !{task.cpus} \\
                -i !{params.genome}v${version}_!{prefix}_index_v$(salmon --version | awk '{print $2}').sidx
            rm gentrome
        '''
}
