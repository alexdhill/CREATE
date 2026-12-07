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
 * Imports
 */
import java.nio.file.Files
import java.nio.file.Paths
import groovy.util.logging.Slf4j
// ERROR -> WARN -> DEBUG -> INFO


/*
 * Handle parameters
 */

params.help = false
if (params.help)
{
    println '''Usage: nextflow run alexdhill/CREATE [--quant/--reference/--discover] [options]
    reference         Build a reference for CREATE
    quant             Quantify RNA-seq reads with CREATE
    discover          Discover novel isoforms [BETA]

options:
    Globals:
        --help                  Print this help message
        --container             Containerization method [docker(default),conda] TODO!
        --outdir                Output directory [REQUIRED]
        --log                   Log level [OFF(default),INFO,DEBUG]
        --exec                  Executor mode [local(default),slurm]
        --force                 Overwrite existing files [default=false]
        --keep                  Keep intermediate files [default=false]
        --limits                Add sample-based resources limits when running locally [default=false]
        --clean                 Clean up working directory (breaks `-resume`!) [default=false]

    --reference
        --genome                Genome assembly [HG38,T2T] [REQUIRED]
        --version               Gencode version [HG38 only] [default=39]
        --index                 Desired index [short,long,single_cell] [default=short]
        --isoquant              Novel isoform annotation [BETA]
        --flank_short           Extend repeat loci by N nt in the short-read index [default=100]
        --flank_scope_short     Loci flanked in the short-read index [all(default),nonexonic]
        --flank_long            Extend repeat loci by N nt in the long-read index [default=0]
        --flank_scope_long      Loci flanked in the long-read index [all(default),nonexonic]
        --flank_single_cell     Extend repeat loci by N nt in the single-cell index [default=100]
        --flank_scope_single_cell  Loci flanked in the single-cell index [nonexonic(default),all]
        --intron_mask           Remove repeats from single-cell intron targets [stranded(default),unstranded,none]
        --decoy_short           Genome decoy for the short-read index [segments(default),masked,genome,none]
                                segments = genome cut at repeat elements >= 100 nt and gaps,
                                           shorter elements N-masked
                                masked = genome with every repeat element N-masked

    --quant
        --samples               Input samples directory [REQUIRED]
        --ref                   CREATE reference directory [REQUIRED]
        --library               Library type [paired_end,nanopore,single_cell] [REQUIRED]
                                NOTE: the reference provided must contain a compatible index
        --metadata              A *named*, two-column CSV file of samples,..conditions.. [REQUIRED]
                                NOTE: the first column must contain sample names/prefixes
        --pattern               File pattern for input samples
        --metadata              An unnamed, two-column CSV file of samples,condition [REQUIRED]
        --export_transcripts    Export transcript quantifications in addition to counts [default=false]
        --parameters            A JSON file of arguments for individual tools [BETA]

    --discover
        --ref                   CREATE reference directory [REQUIRED]
        --dcs                   The DNA/RNA control sequence fasta file [REQUIRED]
        --prefixes              A list of file prefixes for the paired long-short reads [REQUIRED]
        --long_reads            The directory of the long-read sequences [REQUIRED]
        --paired_reads          The directory of the paired-end sequences [REQUIRED]
        --lr_pattern            The pattern for the long-read files [default='*.fastq.gz']
        --pr_pattern            The pattern for the paired-end files [default='*_R{1,2}_*.fastq.gz']
        --dump                  Location to save the 'novel' CREATE reference [default=false]

    Subworkflow-specific options:
        [--exec local]
            --threads           Maximum number of threads to allocate TODO!
            --memory            Maximum memory to allocate TODO!
        [--exec slurm]
            --njobs             Maximum number of jobs to run concurrently [default=15]
            --scratch           Scratch directory for temporary files [default=false]
            --account           The user account to submit jobs
        [--quant --library single_cell]
            --barcodes          A list (txt) of all barcodes used in the experiment [REQUIRED]
            --chemistry         The single-cell chemistry used [dropseq,chromium,chromiumV3(default)]
        [--quant --library nanopore]
            --dcs               File with the DCS/RCS sequence used (for removal) [REQUIRED]
            --max_overhang      Unmap alignments with more than N clipped nt, useful for RE only txomes; 0 disables [default=0]
'''
    System.exit 0
}

params.outdir = ''
params.log = 'OFF'
params.keep = false
params.limits = false
params.threads = 0
params.memory = 0
params.force = false
params.quant = false
params.reference = false
params.discovery = false
if (params.reference)
{
    if (params.quant) {
        log.error("Both --quant and --reference are specified, did you mean to use --ref?")
        throw new IllegalArgumentException('CREATE-seq mode must be specified either "--quant" XOR "--reference"')
    }
    params.genome = ''
    params.isoquant = false
    params.index = ''
    params.txonly = false
    params.reonly = false
    params.intron_mask = 'stranded'
    // Per-platform repeat flanks (chr22 simulation benchmark, Nov 2026):
    //   short        +-100 nt on every locus recovers fragments that overhang
    //                element ends; host-mRNA reads lost to repeats stay ~0.03%.
    //   single_cell  +-100 nt on non-exonic loci only; flanking exonic loci
    //                (3' UTR Alus) moved ~1.5% of host-gene UMIs to repeats.
    //                'Exonic' means overlapping a SAME-STRAND exon (Dec 2026):
    //                loci antisense to every exon they touch are flanked.
    //   long         no flank; full-length reads already reach their locus and
    //                a flank adds spurious partial-alignment calls.
    params.flank_short = 100
    params.flank_scope_short = 'all'
    params.flank_long = 0
    params.flank_scope_long = 'all'
    params.flank_single_cell = 100
    params.flank_scope_single_cell = 'nonexonic'
    // Short-read decoy (chr22 simulation benchmark, Dec 2026): a genome decoy with
    //   the RepeatMasker element bodies taken out keeps intergenic and genomic-DNA
    //   reads off short flanked repeat targets without capturing true repeat reads;
    //   an unmasked genome decoy discarded 37% of free-standing repeat fragments.
    //   'segments' matches 'masked' on chr22 without its ~1.7 Gb of random N fill.
    params.decoy_short = 'segments'
    if (!['stranded','unstranded','none'].contains(params.intron_mask))
    {
        log.error("--intron_mask: ${params.intron_mask}");
        throw new IllegalArgumentException('Intron mask must be one of: stranded, unstranded, none')
    }
    if (!['masked','segments','genome','none'].contains(params.decoy_short))
    {
        log.error("--decoy_short: ${params.decoy_short}");
        throw new IllegalArgumentException('Short-read decoy must be one of: masked, segments, genome, none')
    }
    if (params.containsKey('flank_length')) {
        log.error("--flank_length: ${params.flank_length}");
        throw new IllegalArgumentException('--flank_length was replaced by --flank_short, --flank_long and --flank_single_cell')
    }
    ['short', 'long', 'single_cell'].each { platform ->
        def flank = params.get("flank_${platform}".toString())
        def scope = params.get("flank_scope_${platform}".toString())
        if (!(flank instanceof Number) || flank < 0 || flank != Math.floor(flank)) {
            log.error("--flank_${platform}: ${flank}");
            throw new IllegalArgumentException("Flank length must be a whole number >= 0")
        }
        if (!['all', 'nonexonic'].contains(scope)) {
            log.error("--flank_scope_${platform}: ${scope}");
            throw new IllegalArgumentException("Flank scope must be one of: all, nonexonic")
        }
    }
    if (params.genome=='HG38')
    {
        params.version = 39
        if (params.version < 1)
        {
            log.error("--version: ${params.version}");
            throw new IllegalArgumentException('Gencode version must be at least 1')
        }
    } else if (params.genome=="T2T")
    {
        params.version = -1
        if (params.version!=-1)
        {
            log.error("--version: ${params.version}");
            throw new IllegalArgumentException('Gencode version cannot be specified for T2T genome')
        }
    }
    else if (params.genome!="T2T")
    {
        log.error("--genome: ${params.genome}");
        throw new IllegalArgumentException('Genome must be either "HG38" or "T2T"')
    }
    index = new ArrayList(Arrays.asList(params.index.split(',')))
    index.retainAll(['short','long','single_cell','discover'])
    if (index.size()!=params.index.split(',').size())
    {
        log.error("--index: ${params.index}");
        throw new IllegalArgumentException('index must be one or more of: short, long, single_cell')
    }
}
else if (params.quant)
{
    params.samples = ''
    params.ref = ''
    params.library = 'paired_end'
    params.metadata = ''
    params.export_transcripts = false
    params.parameters = ""
    if (['paired_end','single_end','single_cell'].contains(params.library))
    {
        params.pattern = '*_R{1,2}_*.fastq.gz'
        if (params.library=="single_cell")
        {
            params.chemistry = "chromiumV3"
            if (params.chemistry=='chromiumV3')
            {
                params.barcodes = projectDir+'/assets/3M-february-2018.txt.gz'
            }
            else if (params.chemistry=='chromium')
            {
                params.barcodes = projectDir+'/assets/737K-august-2016.txt.gz'
            }
            else
            {
                params.barcodes = ''
            }
            if (params.barcodes=='')
            {
                log.error("--barcodes: ${params.barcodes}");
                throw new IllegalArgumentException('Barcode list must be specified for DropSeq')
            }
            if (!["chromiumV3","chromium","dropseq"].contains(params.chemistry))
            {
                log.error("--chemistry: ${params.chemistry}");
                throw new IllegalArgumentException('Chemistry must be one of: chromiumV3, chromium, dropseq')
            }
        }
    }
    else if (params.library=='nanopore')
    {
        params.pattern = '*.fastq.gz'
        params.dcs = projectDir+'/assets/dcs.fa'
        params.max_overhang = 0
        params.discovery = false
        if (params.dcs=='')
        {
            log.error("--dcs: ${params.dcs}");
            throw new IllegalArgumentException('DCS/RCS sequence file must be specified')
        }
        if (!(params.max_overhang instanceof Number) || params.max_overhang < 0) {
            log.error("--max_overhang: ${params.max_overhang}");
            throw new IllegalArgumentException('Maximum overhang must be at least 0')
        }
    }
    else if (params.library=='single_end')
    {
        params.pattern = '*_R1_*.fastq.gz'
    }
    else
    {
        log.error("--library: ${params.library}");
        throw new IllegalArgumentException('Library type must be either "paired_end", "single_end", "nanopore", or "single_cell"')
    }
    if (params.samples=='')
    {
        log.error("--samples: ${params.samples}");
        throw new IllegalArgumentException('Input sample directory must be specified')
    }
    if (params.metadata=='')
    {
        log.error("--metadata: ${params.metadata}");
        throw new IllegalArgumentException('Sample metadata file must be specified')
    }
    if (params.ref && (params.ref=='' || !Files.isDirectory(Paths.get(params.ref))))
    {
        log.error("--ref: ${params.ref}");
        throw new IllegalArgumentException('CREATE reference directory must be specified')
    }
}
else if (params.discover)
{
    params.parameters = projectDir+'/assets/NULL'
    params.ref = ''
    if (params.ref=='')
    {
        log.error("--ref: ${params.ref}");
        throw new IllegalArgumentException('CREATE reference directory must be specified')
    }
    params.dcs = projectDir+'/assets/dcs.fa'
    if (params.dcs=='')
    {
        log.error("--dcs: ${params.dcs}");
        throw new IllegalArgumentException('DCS/RCS sequence file must be specified')
    }
    params.long_reads = ''
    params.lr_pattern = '*.fastq.gz'
    if (params.long_reads=='')
    {
        log.error("--long_reads: ${params.long_reads}");
        throw new IllegalArgumentException('Long reads must be specified')
    }
    params.paired_reads = ''
    params.pr_pattern = '*_R{1,2}_*.fastq.gz'
    if (params.paired_reads=='')
    {
        log.error("--paired_reads: ${params.paired_reads}");
        throw new IllegalArgumentException('Paired reads must be specified')
    }
    params.prefixes = ''
    params.dump = ''
}
else
{
    throw new IllegalArgumentException('CREATE-seq mode must be specified either "--quant" or "--reference"')
}
if (params.reference && params.quant)
{
    log.error("--quant: ${params.quant}");
    log.error("--reference: ${params.reference}");
    throw new IllegalArgumentException('CREATE-seq mode must be specified either "--quant" XOR "--reference"')
}
if (!['OFF','INFO','DEBUG'].contains(params.log))
{
    log.error("--log: ${params.log}");
    throw new IllegalArgumentException('Log level must be one of: OFF, INFO, DEBUG')
}
if (params.outdir=='')
{
    log.error("--outdir: ${params.outdir}");
    throw new IllegalArgumentException('Output directory must be specified')
}


if (params.exec=="local")
{
    if (params.threads<0)
    {
        log.error("--threads: ${params.threads}");
        throw new IllegalArgumentException('Maximum number of threads must be at least 0')
    }
    if (params.memory<0)
    {
        log.error("--memory: ${params.memory}");
        throw new IllegalArgumentException('Memory must be at least 0 GB')
    }
    if (params.scratch!=false)
    {
        throw new IllegalArgumentException('Cannot assign scratch directory in local mode')
    }
    params.account = false
    if (params.account!='')
    {
        throw new IllegalArgumentException('Cannot assign account in local mode')
    }
    params.njobs = false
    if (params.njobs!=-1)
    {
        throw new IllegalArgumentException('Cannot assign number of jobs in local mode')
    }
}
else if (params.exec=="slurm")
{
    if (params.threads!=-1)
    {
        throw new IllegalArgumentException('Cannot assign thread limits in slurm mode')
    }
    if (params.memory!=-1)
    {
        throw new IllegalArgumentException('Cannot assign memory limits in slurm mode')
    }
}
else
{
    log.error("--exec: ${params.exec}");
    throw new IllegalArgumentException('Execution mode must be either "local" or "slurm"')
}
params.manage_resources = (params.limits || params.exec!='local')
if (!['docker','conda'].contains(params.container))
{
    throw new IllegalArgumentException('Container must be either "docker" or "conda"')
}


/*
 * Print final parameters
 */
def print_val(k,v)
{
    type=v.getClass().getSimpleName()
    key = k
    while (key.length()<12) key += " "
    switch(type)
    {
        case "Boolean":
            log.info("    $key => \u001B[32m$v\u001B[0m")
            return
        case "String":
            value = v
            value = value.replace(',', '\u001B[0m,\u001B[33m')
            value = value.replace('*', '\u001B[35m*\u001B[33m')
            log.info("    $key => \u001B[33m$value\u001B[0m")
            return
        case "Integer":
            log.info("    $key => \u001B[34m$v\u001B[0m")
            return
        case "Float":
            log.info("    $key => \u001B[34m$v\u001B[0m")
            return
        default:
            log.info("    $key => $v")
            return
    }
}

log.info("Run parameters:")
params.each{k, v -> ['',false,-1,0].contains(v)?:print_val(k,v)}
log.info(" ")

/*
 * Make CREATE workflow selector
 */
include { REFERENCE } from './workflow/reference/reference.nf'
include { QUANT } from './workflow/quant/quant.nf'
include { DISCOVER } from './workflow/discover/discover.nf'

workflow CREATE
{
    if (params.get('quant')!=null && params.get('quant')==true) QUANT()
    else if (params.get('reference')!=null && params.get('reference')==true) REFERENCE()
    else if (params.get('discover')!=null && params.get('discover')==true) DISCOVER()
}


/*
 * Run CREATE
 */
workflow { CREATE() }
