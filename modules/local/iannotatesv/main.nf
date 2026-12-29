process IANNOTATESV {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'docker://blancojmskcc/iannotatesv:2.0.0':
        'blancojmskcc/iannotatesv:2.0.0' }"

    input:
    tuple val(meta), path(filtered_tsv), path(annote)
    val(refVersion)

    output:
    tuple val(meta), file("*_Annotated.txt")    , emit: txt
    tuple val(meta), file("*_Annotated.json")   , emit: json
    tuple val(meta), file("*_Annotated.xlsx")   , emit: xlsx
    tuple val(meta), file("*_functional.txt")   , emit: ftxt
    tuple val(meta), file("*_SOMTIC_SV_OUT.tsv"), emit: tsv
    tuple val(meta), file("*_SOMTIC_SV_ANN.tsv"), emit: ann
    path "versions.yml"                         , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def ref = (refVersion == "GRCh37" || refVersion == "HG19VS") ? "hg19" : 
              (refVersion == "GRCh38") ? "hg38" : "" 
    def key_genes = file("${params.target_genes}").text
    def panel_genes = file("${params.panel_genes}").text

    """

    sed -i 's/ /\\t/g' ${annote}

    tr ' ' '\\t' < ${annote} > temp.tsv && mv temp.tsv ${annote}
    
    iAnnotateSV \\
        -i ${annote} \\
        -ofp ${prefix} \\
        -r  ${ref}  \\
        -d  3000 \\
        -o .  \\
        -v \\
        ${args}

    cut -f1-22 ${filtered_tsv} > ${prefix}_OUT_ANN.tsv
    cut -f23-24 ${filtered_tsv} > ${prefix}_CROSSV_ANN.tsv
    cut -f1-13 ${prefix}_Annotated.txt > ${prefix}_AnnotatedSV.txt
    cut -f14-23 ${prefix}_Annotated.txt > ${prefix}_AnnotatedNotes.txt

    if [ -f ${prefix}_CROSSV_ANN.tsv ]; then
       paste ${prefix}_AnnotatedNotes.txt ${prefix}_CROSSV_ANN.tsv > ${prefix}_AnnotatedEnd.txt
    else
       ${prefix}_AnnotatedNotes.txt > ${prefix}_AnnotatedEnd.txt
    fi
    paste ${prefix}_OUT_ANN.tsv ${prefix}_AnnotatedSV.txt ${prefix}_AnnotatedEnd.txt > ${prefix}_SOMTIC_SV_ANN.tsv

    sed -i 's/\\r//g' ${prefix}_SOMTIC_SV_ANN.tsv
    input_file=\"${prefix}_SOMTIC_SV_ANN.tsv\"
    output_file=\"${prefix}_SOMTIC_SV_OUT.tsv\"

    header=\"TumorId\tSignificance\tSV_BC\tChr1\tPos1\tID\tREF\tALT\tQUAL\tFILTER\tCIEND\tCIPOS\tChr2\tPos2\tSV_LENGTH\tSVMETHOD\tSV_Type\tSUPP_VEC\tSUPP\tSTRANDS\tPairEndReadSupport\tSplitReadSupport\tConnection_Type\tTumorReadCount\tCHROM\tPOS\tstr1\tCHR2\tEND\tstr2\tGene1\tTranscript1\tSite1Description\tGene2\tTranscript2\tSite2Description\tFusion\tCosmic_Fusion_Counts\trepName-repClass-repFamily:-site1\trepName-repClass-repFamily:-site2\tCC_Chr_Band\tCC_Tumour_Types(Somatic)\tCC_Cancer_Syndrome\tCC_Mutation_Type\tCC_Translocation_Partner\tDGv_Name-DGv_VarType-site1\tDGv_Name-DGv_VarType-site2\tCROSSV_NOTE\tCROSSV_VEC\"
    echo \"\$header\" > \$output_file

    ID=${meta.id}

    qual_col=7
    suppvec_col=16
    supp_col=17
    gene1col=29
    gene2col=32

    int_threshold=3
    qual_threshold=450

    declare -a allow_list=${panel_genes}

    allow_pattern=\$(IFS=\"|\"; echo \"\${allow_list[*]}\")

    declare -a key_list=${key_genes}

    key_pattern=\$(IFS=\"|\"; echo \"\${key_list[*]}\")

    awk -v v_col=\"\$suppvec_col\" -v w_col=\"\$qual_col\" -v x_col=\"\$supp_col\" -v y_col=\"\$gene1col\" -v z_col=\"\$gene2col\" -v threshold=\"\$int_threshold\" -v pattern=\"\$allow_pattern\" -v key=\"\$key_pattern\" -v qual=\"\$qual_threshold\" -v ID_col=\"\$ID\" '
    {FS=\"\\\\t\"}{
      v_value = \$v_col;
      w_value = \$w_col;
      x_value = \$x_col;
      y_value = \$y_col;
      z_value = \$z_col;

      print \"Processing line: \" NR;
      print \"x_value: \" x_value, \"y_value: \" y_value, \"z_value: \" z_value, \"w_value: \" w_value;
      print \"Matches pattern? y_value: \" (y_value ~ pattern), \"z_value: \" (z_value ~ pattern);

      if (((y_value ~ key || z_value ~ key) && w_value > qual) || ((v_value ~ "00000" || \$0 ~ "\tMatched to CrosSV query\t") && x_value <= threshold)) {
        print \"Line \" NR \" passed the filter.\";
        print ID_col\"\t\"\"KeyGene\"\"\t\"\$0 >> \"'\$output_file'\"
    } else if ((x_value > threshold && (y_value ~ pattern || z_value ~ pattern) && w_value > qual) || ((v_value ~ "00000" || \$0 ~ "\tMatched to CrosSV query\t") && x_value <= threshold)) {
        print \"Line \" NR \" passed the filter.\";
        print ID_col\"\t\\t\"\$0 >> \"'\$output_file'\"

    } else {
        print \"Line \" NR \" did not pass the filter.\";
    }
    }' \"\$input_file\"

    echo \"Filtering complete. Results saved to \$output_file.\"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        iannotatesv: "1.2.1"
    END_VERSIONS
    """
    stub:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_SOMTIC_SV_OUT.tsv
    touch ${prefix}_SOMTIC_SV_ANN.tsv
    touch ${prefix}_Annotated.txt
    touch ${prefix}_Annotated.json
    touch ${prefix}_Annotated.xlsx
    touch ${prefix}_functional.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        iannotatesv: "1.2.1"
    END_VERSIONS
    """
}
