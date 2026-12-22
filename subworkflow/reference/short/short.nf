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
 

include { salmon_index } from '../../../modules/salmon/salmon_index/salmon_index.nf'
include { salmon_index_decoy } from '../../../modules/salmon/salmon_index/salmon_index_decoy.nf'
include { make_masked_decoy } from '../../../modules/bedtools/make_masked_decoy/make_masked_decoy.nf'

workflow SHORT
{
    take:
        complete // [complete.gtf, complete.fa, genome]
        regions  // RepeatMasker BED, or assets/NULL when none was downloaded
    main:
        if (params.index.split(',').contains('short'))
        {
            if (params.decoy_short == 'none')
            {
                complete
                | map{dat -> dat[1]}
                | combine(["short"])
                | salmon_index
            }
            else
            {
                // --decoy_short masked|genome: see make_masked_decoy
                complete
                | map{dat -> dat[2]}
                | combine(regions) // [genome.fa, repeats.bed]
                | make_masked_decoy
                | set{decoy}

                complete
                | map{dat -> dat[1]}
                | combine(decoy) // [complete.fa, decoy.fa, decoys.txt]
                | combine(["short"])
                | salmon_index_decoy
            }
        }
}
