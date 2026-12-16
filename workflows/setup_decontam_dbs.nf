// FCS-GX is shared across all enabled screens. Optional post-FCS searches
// prepare their own protein and nucleotide databases in CONTAMINATION_POST_FCS.
nextflow.enable.dsl=2

include { FCS_DB_GET } from '../modules/fcs_dbgx.nf'

workflow SETUP_DECONTAM_DBS {
    main:
    def gxdb_profile  = params.gxdb_profile  ?: 'all'
    def gxdb_manifest = params.gxdb_manifest ?: (
        gxdb_profile == 'test-only'
            ? 'https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/database/test-only/test-only.manifest'
            : 'https://ftp.ncbi.nlm.nih.gov/genomes/TOOLS/FCS/database/latest/all.manifest'
    )
    def gxdb_dir_path = file(params.gxdb_dir ?: "${params.db_base}/fcs-gx")
    def gxdb_force = (params.gxdb_force ?: false) as boolean

    FCS_DB_GET(Channel.value(gxdb_manifest), Channel.value(gxdb_dir_path.toString()), Channel.value(gxdb_force))

    emit:
    gxdb_dir = FCS_DB_GET.out.out_dir
}
