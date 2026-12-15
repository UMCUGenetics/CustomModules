process ParseSamplesheet {
    tag "DIMS ParseSamplesheet"
    label 'ParseSamplesheet'
    container = 'ghcr.io/umcugenetics/dims:v1.4.0'

    input:
       path(samplesheet) 
       val(preprocessing_scripts_dir)

    output:
       path('init.RData'), emit: rdata_file
       path('replication_pattern.txt'), emit: repl_pattern_txtfile

    script:
        """
        Rscript ${projectDir}/CustomModules/DIMS/ParseSamplesheet.R \
                $samplesheet \
                $preprocessing_scripts_dir
        """
}
