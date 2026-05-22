process IANNOTATESV {
    tag "$meta.patient"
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
    def prefix = task.ext.prefix ?: "${meta.patient}"
    def ref = (refVersion == "GRCh37" || refVersion == "HG19VS") ? "hg19" : 
              (refVersion == "GRCh38") ? "hg38" : "" 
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
       paste ${prefix}_CROSSV_ANN.tsv ${prefix}_AnnotatedNotes.txt > ${prefix}_AnnotatedEnd.txt
    else
       ${prefix}_AnnotatedNotes.txt > ${prefix}_AnnotatedEnd.txt
    fi
    paste ${prefix}_OUT_ANN.tsv ${prefix}_AnnotatedSV.txt ${prefix}_AnnotatedEnd.txt > ${prefix}_SOMTIC_SV_ANN.tsv

    sed -i 's/\\r//g' ${prefix}_SOMTIC_SV_ANN.tsv
    input_file=\"${prefix}_SOMTIC_SV_ANN.tsv\"
    output_file=\"${prefix}_SOMTIC_SV_OUT.tsv\"

    header=\$(head -1 \$input_file)
    header_id=\"TumorId\t\"
    echo \"\$header_id\$header\" > \$output_file

    ID=${meta.id}

    qual_col=7
    suppvec_col=16
    supp_col=17
    gene1col=29
    gene2col=32

    int_threshold=2
    qual_threshold=500
    delly_called=1

    declare -a allow_list=(\"AKT1\" \"ALK\" \"APC\" \"AR\" \"ARAF\" \"ARID1A\" \"ARID2\" \"ASXL1\" \"ATM\" \"B2M\" \"BAP1\" \"BCL2\" \"BCOR\" \"BRAF\" \"BRCA1\" \"BRCA2\" \"CARD11\" \"CBFB\" \"CBL\" \"CCND1\" \"CD79B\" \"CDH1\" \"CDK12\" \"CDK4\" \"CDKN2A\" \"CHEK2\" \"CIC\" \"CREBBP\" \"CTCF\" \"CTNNB1\" \"DICER1\" \"DIS3\" \"DNMT3A\" \"EGFR\" \"EIF1AX\" \"EP300\" \"ERBB2\" \"ERBB3\" \"ERCC2\" \"ESR1\" \"ETV6\" \"EZH2\" \"FBXW7\" \"FGFR1\" \"FGFR2\" \"FGFR3\" \"FGFR4\" \"FLT3\" \"FOXA1\" \"FOXL2\" \"FOXO1\" \"FOXP1\" \"FUBP1\" \"GATA3\" \"GNA11\" \"GNAQ\" \"GNAS\" \"H3-3A\" \"H3C2\" \"HRAS\" \"IDH1\" \"IDH2\" \"IKZF1\" \"INPPL1\" \"JAK1\" \"JAK2\" \"KDM6A\" \"KEAP1\" \"KIT\" \"KNSTRN\" \"KRAS\" \"MAP2K1\" \"MAP2K2\" \"MAPK1\" \"MAX\" \"MDM2\" \"MED12\" \"MET\" \"MLH1\" \"MSH2\" \"MSH3\" \"MSH6\" \"MTOR\" \"MYC\" \"MYCN\" \"MYD88\" \"MYOD1\" \"NF1\" \"NFE2L2\" \"NOTCH1\" \"NPM1\" \"NRAS\" \"NTRK1\" \"NTRK2\" \"NTRK3\" \"NUP93\" \"PAK7\" \"PALB2\" \"PDGFRA\" \"PHF6\" \"PIK3CA\" \"PIK3CB\" \"PIK3R1\" \"PIK3R2\" \"PIM1\" \"PMS2\" \"POLE\" \"POT1\" \"PPM1D\" \"PPP2R1A\" \"PPP6C\" \"PRKCI\" \"PTCH1\" \"PTEN\" \"PTPN11\" \"RAC1\" \"RAD54L\" \"RAF1\" \"RB1\" \"RET\" \"RHOA\" \"RIT1\" \"ROS1\" \"RRAS2\" \"RXRA\" \"SETD2\" \"SF3B1\" \"SMAD3\" \"SMAD4\" \"SMARCA4\" \"SMARCB1\" \"SOS1\" \"SPOP\" \"SRSF2\" \"STAT3\" \"STK11\" \"STK19\" \"TCF7L2\" \"TERT\" \"TET2\" \"TGFBR1\" \"TGFBR2\" \"TP53\" \"TP63\" \"TSC1\" \"TSC2\" \"U2AF1\" \"VHL\" \"XPO1\")


    allow_pattern=\$(IFS=\"|\"; echo \"\${allow_list[*]}\")

    awk -v v_col=\"\$suppvec_col\" -v w_col=\"\$qual_col\" -v x_col=\"\$supp_col\" -v y_col=\"\$gene1col\" -v z_col=\"\$gene2col\" -v threshold=\"\$int_threshold\" -v pattern=\"\$allow_pattern\" -v qual=\"\$qual_threshold\" -v delly=\"\$delly_called\" -v ID_col=\"\$ID\" '
    {FS=\"\\\\t\"}{
      v_value = \$v_col;
      w_value = \$w_col;
      x_value = \$x_col;
      y_value = \$y_col;
      z_value = \$z_col;

      print \"Processing line: \" NR;
      print \"x_value: \" x_value, \"y_value: \" y_value, \"z_value: \" z_value, \"w_value: \" w_value;
      print \"Matches pattern? y_value: \" (y_value ~ pattern), \"z_value: \" (z_value ~ pattern);

      if ((x_value > threshold && (y_value ~ pattern || z_value ~ pattern) && w_value > qual && (substr(v_value, 1, 1)) ~ delly ) || (\$0 ~ "\tAdded from prior query" || \$0 ~ "\tMatched to CrosSV query\t")) {
        print \"Line \" NR \" passed the filter.\";
        print ID_col\"\t\"\$0 >> \"'\$output_file'\"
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
    def prefix = task.ext.prefix ?: "${meta.patient}"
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
