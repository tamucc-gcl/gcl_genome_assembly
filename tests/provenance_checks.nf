nextflow.enable.dsl=2
include { RUN_PROVENANCE } from '__REPO__/workflows/run_provenance.nf'
workflow {
    def root=file(params.provenance_fixture_root ?: '/tmp/chimera-nxf-runtime/provenance-fixtures');root.mkdirs()
    def one=file("${root}/one/versions.tsv");one.parent.mkdirs()
    def two=file("${root}/two/versions.tsv");two.parent.mkdirs()
    one.text='tool\tversion\nminimap2\t2.29\n'
    two.text='process\ttool\tversion\nMAP\tminimap2\t2.30\n'
    def mode=System.getenv('PROVENANCE_CASE') ?: 'nonempty'
    def three=file("${root}/spaced task/plot_versions.tsv");three.parent.mkdirs()
    three.text='process\ttool\tversion\nGRETL\tgretl\t0.1.1\n'
    def inputs=mode=='empty' ? Channel.empty() : mode=='nested' ? Channel.of(one,[two,[one,three]],[],two) : Channel.of(one,two)
    RUN_PROVENANCE(inputs)
    RUN_PROVENANCE.out.versions.toList().view { paths ->
        assert paths.size()==1
        assert paths[0].text.readLines().size()==(mode=='empty' ? 1 : mode=='nested' ? 4 : 3)
        assert paths[0].text.startsWith('tool\tversion\tprocess\tsource')
        def provenance=new groovy.json.JsonSlurper().parseText(paths[0].parent.resolve('run_provenance.json').text)
        assert provenance.sources.size()==(mode=='empty' ? 0 : mode=='nested' ? 3 : 2)
        assert provenance.sources.every { it.path instanceof String }
        assert provenance.issues==0
        if(mode=='nested') assert provenance.sources.any { it.path.endsWith('/spaced task/plot_versions.tsv') }
        'PASS: always-on provenance closes for '+mode+' versions with real production collector'
    }
}
