# CTCF Peaks from wang_et_al
rule CTCF:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/CTCF/Wangetal_hg38.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_ctcf.{bedflanks}"),
    shell:
        """
        bedtools coverage -b {input.anno} -a {input.bed} > {output}
        """

rule ultraconserved:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/ultraconserved/ultraconserved_hg38_muliz120M_sort.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_ultraconserved.{bedflanks}"),
    shell:
        """
        bedtools coverage -b {input.anno} -a {input.bed} > {output}
        """

# gc content from ucsc
rule GC:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/GC/gc5Base.bedGraph.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        t1=temp("beds/{set}/{set}{format}_gc.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/mean_map.py {input.bed} {input.anno}  > {output.t1}
        """

# ensemble genome build temporary genenames and attribute extraction
rule gene_model_tmp:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        merg="beds/{set}/{set}{format}_nochr_merged.{bedflanks}",
        anno=ANNOT_DIR + "/ensembl_gff3/Homo_sapiens.GRCh38.96.chr.gtf.gz",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_gm_tmp.{bedflanks}"),
    shell:
        """
        # HTSlib selects BED coordinates by region filename. Link the same bytes locally.
        regions={output:q}.regions.bed
        trap 'rm -f -- "$regions"' EXIT
        ln -srf -- {input.merg:q} "$regions"
        tabix {input.anno:q} -R "$regions" | awk '{{ if ($0 ~ "transcript_id") print $0; else print $0" transcript_id \\"\\";"; }}' | gtf2bed - | cut -f1,2,3,8,10  > {output}
        """

# genemodels
rule gene_model:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno="beds/{set}/{set}{format}_gm_tmp.{bedflanks}",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_genemodel.{bedflanks}"),
    shell:
        """
        paste <( bedtools coverage -b <(grep "exon" {input.anno}) -a {input.bed} | cut -f 1,2,3,5 ) <(bedtools coverage -b <(grep "transcript" {input.anno}) -a {input.bed} | cut -f 5 ) <(bedtools coverage -b <(grep "gene" {input.anno} ) -a {input.bed} | cut -f 5) <( bedtools coverage -b <( grep "start_codon" {input.anno} ) -a {input.bed} | cut -f 5 ) <( bedtools coverage -b <(grep "stop_codon" {input.anno}) -a {input.bed} | cut -f 5) <(bedtools coverage -b <(grep "three_prime_utr" {input.anno}) -a {input.bed} | cut -f 5 ) <(bedtools coverage -b <(grep "five_prime_utr" {input.anno}) -a {input.bed} | cut -f 5 ) <(bedtools coverage -b <(grep "CDS" {input.anno}) -a {input.bed} | cut -f 5 ) > {output}
        """

rule gene_model_dist:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/ensembl_gff3/Homo_sapiens.GRCh38.96.chr.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_genetic_dist.{bedflanks}"),
    shell:
        """
        grep "exon" {input.anno} | bedtools closest -d -t first -b stdin -a {input.bed} |cut -f 1,2,3,9 |paste - <(grep "gene" {input.anno} | bedtools closest -d -t first -b stdin -a {input.bed} | cut -f 9)|paste - <(grep "start_codon" {input.anno} |bedtools closest -d -t first -b stdin -a {input.bed} | cut -f 9 ) >> {output} 
        
        """

# gene names necessary for PlI extraction
rule gene_names:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/ensembl_gff3/Homo_sapiens.GRCh38.96.chr.GENES.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        "beds/{set}/{set}{format}_genenames.{bedflanks}",
    shell:
        """
        bedtools map -b {input.anno} -a {input.bed} -c 4 -o distinct > {output}
        """

# PLi
rule pli:
    input:
        gn="beds/{set}/{set}{format}_genenames.{bedflanks}",
        pli=ANNOT_DIR + "/gnomad/pli_exac.csv",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_pli.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/PLIextract.py {input.gn} {input.pli} {output}
        
        """

# retrieving mean and max CADD scores from cadd_10score.bed.gz
rule cadd_PC_phylop:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/PhastCons/CADD_PC_PhyloP_scores.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_CADD_PC_PhyloP_maxsum.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/rule_cadd_PC_phylop.py {input.bed} {input.anno}  > {output}
        """

rule cadd_features_1_7:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/CADD/summarized_cadd_features.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_cadd_features_1_7_maxsum.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/rule_cadd_features.py {input.bed} {input.anno}  > {output}
        """


rule cadd2:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/CADD/CADD_GRCh38-v1.7.bedGraph_10PHRED.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_cadd2_count.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/count_map.py {input.bed} {input.anno}  > {output}
        """

rule gerp:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/gerp/gerp_score2_hg38_MAM_90q.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_gerp_max.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/max_map.py {input.bed} {input.anno}  > {output}
        """

rule gerp2:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/gerp/gerp_score2_hg38_MAM_90q.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_gerp2_count.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/count_map.py {input.bed} {input.anno}  > {output}
        """


rule LINSIGHT:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/linsight/LINSIGHT_hg38_sort.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_linsight_sum.{bedflanks}"),
    shell:
        """
         python {workflow.basedir}/scripts/sum_map.py {input.bed} {input.anno}  > {output}
        """

# enhancer promoter links
rule EP:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        ep=ANNOT_DIR + "/enhancer-promoter-links/sorted_encode.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        o1=temp("beds/{set}/{set}{format}_EP.{bedflanks}"),
    shell:
        """
        bedtools closest -d -t first -a {input.bed} -b {input.ep} | python {workflow.basedir}/scripts/annotateHIC.py /dev/stdin {output.o1}
        """

# frequently interacting regulatory elements
rule fire:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/FIRE/fire_{celllines}.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_fire_{celllines}.{bedflanks}"),
    shell:
        """
        bedtools map -a {input.bed} -b {input.anno} -c 4,4 -o max,min > {output}
        """


rule fire2:
    input:
        expand("beds/{{set}}/{{set}}{{format}}_fire_{fire}.{{bedflanks}}", fire=CL),
    output:
        temp("beds/{set}/{set}{format}_fire.{bedflanks}"),
    shell:
        "paste {input} > {output}"


# hic data hESC hg18
rule HIC_hESC:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        hic=ANNOT_DIR + "/hic/hESC/combined/sorted.total.combined.domain",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        o1=temp("beds/{set}/{set}{format}_HIC_hESC.{bedflanks}"),
    shell:
        """
        bedtools closest -d -t first -a {input.bed} -b {input.hic} | python {workflow.basedir}/scripts/annotateHIC.py /dev/stdin {output.o1}
        """

# hic data from encode
rule HIC_encode:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        hic=ANNOT_DIR + "/Encode-HIC/{cells}/sorted_{tad}.bed.gz",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        o1=temp("beds/{set}/{set}{format}_encode_{cells}_{tad}_hic.{bedflanks}"),
    shell:
        """
        bedtools closest -d -t first -a {input.bed} -b {input.hic} | python {workflow.basedir}/scripts/annotateHIC.py /dev/stdin {output.o1}
        """


# merging encode HIC data
rule mergetad:
    input:
        expand("beds/{{set}}/{{set}}{{format}}_encode_{cells}_{tad}_hic.{{bedflanks}}", cells=CELLS, tad=TAD),
    output:
        temp("beds/{set}/{set}{format}_HIC.{bedflanks}"),
    shell:
        "paste {input} > {output}"

# micro syntenic regions
rule microsynteny:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        hic=ANNOT_DIR + "/synteny/microsynteny.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        o1=temp("beds/{set}/{set}{format}_microsynteny.{bedflanks}"),
    shell:
        """
        bedtools closest -d -t first -a {input.bed} -b {input.hic} | python {workflow.basedir}/scripts/annotateHIC.py /dev/stdin {output.o1}
        """


rule ccr:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/ccr/ccrs.all.bed.gz",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_ccr_mean.{bedflanks}"),
    shell:
        """
        bedtools map -a {input.bed} -b {input.anno} -c 4 -o max > {output}
        """

# directionality index of HIC data from genomegitar database
rule genomegitar1:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/genomegitar/{gg}/DI_sort.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_genomegitar_{gg}.{bedflanks}"),
    shell:
        """
        bedtools map -a {input.bed} \
        -b {input.anno} -c 4,4 -o max,min > {output}
        """

rule genomegitar2:
    input:
        expand("beds/{{set}}/{{set}}{{format}}_genomegitar_{gg}.{{bedflanks}}", gg=genomegitars),
    output:
        temp("beds/{set}/{set}{format}_DI.{bedflanks}"),
    shell:
        "paste {input} > {output}"

rule genomegitar3:
    input:
        "beds/{set}/{set}{format}_DI.{bedflanks}",
    output:
        maxgg=temp("beds/{set}/{set}{format}_DI_max.{bedflanks}"),
        mingg=temp("beds/{set}/{set}{format}_DI_min.{bedflanks}"),
    shell:
        """
        cut -f 4,5,9,10,14,15,19,20,24,25,29,30,34,35,39,40,44,45,49,50,54,55,59,60,64,65,69,70,74,75,79,80,84,85,89,90 {input} | awk '{{m=$1;for(i=1;i<=NF;i++)if($i<m)m=$i;print m}}' > {output.mingg}
        cut -f 4,5,9,10,14,15,19,20,24,25,29,30,34,35,39,40,44,45,49,50,54,55,59,60,64,65,69,70,74,75,79,80,84,85,89,90 {input} | awk '{{m=$1;for(i=1;i<=NF;i++)if($i>m)m=$i;print m}}' > {output.maxgg}"""


rule MPC:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/MPC/transcript_constraints_hg38liftover.bg.gz",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_MPC_mean.{bedflanks}"),
    shell:
        """
        bedtools map -a {input.bed} -b {input.anno} -c 4 -o mean > {output}
        """

rule zoonomia:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/zoonomia/cleaned_summarized_zoonomia.bed.gz",
        index=ANNOT_DIR + "/zoonomia/cleaned_summarized_zoonomia.bed.gz.tbi",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_zoonomia_max_min_mean.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/zoonomia_tabix_map.py {input.bed} {input.anno} > {output}
        """

rule boundary_score:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/boundary_score/boundary_score.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_boundary_score_count_sum.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/rule_boundary_score.py {input.bed} {input.anno}  > {output}
        """

rule screen:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/screen/GRCh38-cCREs_sorted.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_screen_counts.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/rule_screen.py {input.bed} {input.anno}  > {output}
        """


rule RemapTF:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/ReMap/reMapDensity2022.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_remapTF_mean.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/mean_map2.py {input.bed} {input.anno}  > {output}
        """

# various regulatory and epigenetic features from ENCODE (see ENCODE list)
rule encode:
    input:
        merg="beds/{set}/{set}{format}_nochr_merged.{bedflanks}",
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/encode/{encodes}/{encodes}_merged_90quant.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_encode_{encodes}_mean.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/rule_encode.py {input.bed} {input.anno}  > {output}
        """

rule encode2:
    input:
        expand("beds/{{set}}/{{set}}{{format}}_encode_{encodes}_mean.{{bedflanks}}", encodes=ENCODES),
    output:
        temp("beds/{set}/{set}{format}_encode.{bedflanks}"),
    shell:
        "paste {input} > {output}"

# genome states infered from chromHMM
rule chromHMM_MAX:
    input:
        bed="beds/{set}/{set}{format}_nochr.{bedflanks}",
        anno=ANNOT_DIR + "/chromhmm/chromHMM_GRCh38.bg.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_chromHMM_max.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/rule_chromHMM.py {input.bed} {input.anno}  > {output}
        """


rule Fantom5_counts:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/fantom5/F5.hg38.enhancers_sort.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_f5_counts.{bedflanks}"),
    shell:
        """
        bedtools coverage -a {input.bed} -b {input.anno} -counts  > {output}
        """


rule HI:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/DDD_HI/hg38_HI_Predictions_version3_sort.bed",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    output:
        temp("beds/{set}/{set}{format}_dddhi.{bedflanks}"),
    shell:
        """
        bedtools map -a {input.bed} -b {input.anno} -c 5 -o max > {output}
        """

rule deepc:
    input:
        bed="beds/{set}/{set}{format}_wchr.{bedflanks}",
        anno=ANNOT_DIR + "/deepc/saliencies_merged_gm12878_5kb_10bp.bed.gz",
    conda:
        "../envs/preprocessing.yml"
    container:
        container_for("preprocessing")
    output:
        temp("beds/{set}/{set}{format}_deepc.{bedflanks}"),
    shell:
        """
        python {workflow.basedir}/scripts/max_map.py {input.bed} {input.anno}  > {output}
        """


rule complete_CB_annotation:
    input:
        input="input/id_{set}.{format}",
        cadd_features_1_7="beds/{set}/{set}{format}_cadd_features_1_7_maxsum.{bedflanks}",
        cadd="beds/{set}/{set}{format}_CADD_PC_PhyloP_maxsum.{bedflanks}",
        cadd2="beds/{set}/{set}{format}_cadd2_count.{bedflanks}",
        ccr="beds/{set}/{set}{format}_ccr_mean.{bedflanks}",
        chromHMM="beds/{set}/{set}{format}_chromHMM_max.{bedflanks}",
        ctcf="beds/{set}/{set}{format}_ctcf.{bedflanks}",
        di_min="beds/{set}/{set}{format}_DI_min.{bedflanks}",
        di_max="beds/{set}/{set}{format}_DI_max.{bedflanks}",
        encode="beds/{set}/{set}{format}_encode.{bedflanks}",
        ep="beds/{set}/{set}{format}_EP.{bedflanks}",
        fire="beds/{set}/{set}{format}_fire.{bedflanks}",
        gc="beds/{set}/{set}{format}_gc.{bedflanks}",
        gm="beds/{set}/{set}{format}_genemodel.{bedflanks}",
        gerp="beds/{set}/{set}{format}_gerp_max.{bedflanks}",
        gerp2="beds/{set}/{set}{format}_gerp2_count.{bedflanks}",
        hic="beds/{set}/{set}{format}_HIC.{bedflanks}",
        hesc="beds/{set}/{set}{format}_HIC_hESC.{bedflanks}",
        microsyn="beds/{set}/{set}{format}_microsynteny.{bedflanks}",
        mpc="beds/{set}/{set}{format}_MPC_mean.{bedflanks}",
        pli="beds/{set}/{set}{format}_pli.{bedflanks}",
        remapTF="beds/{set}/{set}{format}_remapTF_mean.{bedflanks}",
        f5="beds/{set}/{set}{format}_f5_counts.{bedflanks}",
        hi="beds/{set}/{set}{format}_dddhi.{bedflanks}",
        deepc="beds/{set}/{set}{format}_deepc.{bedflanks}",
        ultrac="beds/{set}/{set}{format}_ultraconserved.{bedflanks}",
        g_dist="beds/{set}/{set}{format}_genetic_dist.{bedflanks}",
        linsight="beds/{set}/{set}{format}_linsight_sum.{bedflanks}",
        zoonomia="beds/{set}/{set}{format}_zoonomia_max_min_mean.{bedflanks}",
        boundary_score="beds/{set}/{set}{format}_boundary_score_count_sum.{bedflanks}",
        screen="beds/{set}/{set}{format}_screen_counts.{bedflanks}",
        header=ANNOT_DIR + "/header.txt",
    output:
        "beds/{set}/{set}{format}_matrix.{bedflanks}",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    shell:
        """
        paste <(cut -f1-3 {input.input}) \
        <(cut -f8-35 {input.cadd_features_1_7}) \
        <(cut -f4-9 {input.cadd}) \
        <(cut -f4 {input.cadd2}) \
        <(cut -f4 {input.ccr}) \
        <(cut -f4-28 {input.chromHMM}) \
        <(cut -f4,5,7 {input.ctcf}) \
        <(cut -f1 {input.di_min}) \
        <(cut -f1 {input.di_max}) \
        <(cut -f4,5,9,10,14,15,19,20,24,25,29,30,34,35,39,40,44,45,49,50,54,55,59,60,64,65 {input.encode}) \
        <(cut -f4-7 {input.ep}) \
        <(cut -f4,5,9,10,14,15,19,20,24,25 {input.fire}) \
        <(cut -f4 {input.gc}) \
        <(cut -f4-11 {input.gm}) \
        <(cut -f4 {input.gerp}) \
        <(cut -f4 {input.gerp2}) \
        <(cut -f4,5,6,7,11,12,13,14,18,19,20,21,25,26,27,28 {input.hic}) \
        <(cut -f4-7 {input.hesc}) \
        <(cut -f4-7 {input.microsyn}) \
        <(cut -f4 {input.mpc}) \
        <(cut -f4 {input.pli}) \
        <(cut -f4,5,6 {input.g_dist}) \
        <(cut -f4 {input.f5}) \
        <(cut -f4 {input.hi}) \
        <(cut -f4 {input.deepc}) \
        <(cut -f4,5,7 {input.ultrac}) \
        <(cut -f4 {input.linsight}) \
        <(cut -f4-6 {input.zoonomia}) \
        <(cut -f4-5 {input.boundary_score}) \
        <(cut -f4-5 {input.remapTF}) \
        <(cut -f4-13 {input.screen}) | cat {input.header} - > {output}
        """
if config["sequence_model"]:
    rule final_table:
        input:
            matrix="beds/{set}/{set}{format}_matrix.bed",
            up="beds/{set}/{set}{format}_matrix.bedup{flanksize}",
            down="beds/{set}/{set}{format}_matrix.beddown{flanksize}",
            SB="beds/{set}/{set}{format}_DBfeatures.bed",
            SBref="beds/{set}/{set}{format}_SBreffeatures.bed",
            SBtrue="beds/{set}/{set}{format}_SBfeatures.bed",
            up_order="beds/{set}/{set}{format}_CBinput_up_order{flanksize}.txt",
            down_order="beds/{set}/{set}{format}_CBinput_down_order{flanksize}.txt",
            genome=ANNOT_DIR + "/ucsc/hg38.fa.sorted.genome",
            
        output:
            CB="beds/{set}/{set}{format}_CBfinal{flanksize}.bed",
            SB="beds/{set}/{set}{format}_SBfinal{flanksize}.bed",

        conda:
            "../envs/SV.yml"
        container:
            container_for("sv")
        shell:
            """
            touch {input.SBtrue}
            touch {input.SBref}
            python {workflow.basedir}/scripts/CB_final.py {input.matrix} {input.up} {input.down} {input.genome} {input.up_order} {input.down_order} {output.CB}
            paste {output.CB} <(cut -f5- {input.SB}) > {output.SB}
            """

    if config.get("mode", "training") == "training":
        rule training_mode:
            input:
                CB="beds/{set}/{set}{format}_CBfinal{flanksize}.bed",
                SB="beds/{set}/{set}{format}_DBfeatures.bed",
                XB="beds/{set}/{set}{format}_SBfinal{flanksize}.bed",
                input="input/id_{set}.{format}",
            output:
                "beds/{set}/{set}{format}_generated_models{flanksize}.txt"
            conda:
                "../envs/training.yml"
            container:
                container_for("training")
            shell:
                """
                python {workflow.basedir}/scripts/training.py {input.CB} {input.SB} {input.XB} {input.input} {wildcards.flanksize} {wildcards.set} > {output}
                """
    elif config.get("mode", "scoring") == "scoring":
        if config.get("all_scores", False):
            rule scoring_mode:
                input:
                    input="input/id_{set}.{format}",
                    XB="beds/{set}/{set}{format}_SBfinal{flanksize}.bed",
                    SB="beds/{set}/{set}{format}_SBfeatures.bed",
                    SBref="beds/{set}/{set}{format}_SBreffeatures.bed",
                    DB="beds/{set}/{set}{format}_DBfeatures.bed",
                output:
                    scored="beds/{set}/output/{set}{format}_score{flanksize}.bed"
                conda:
                    "../envs/training.yml"
                container:
                    container_for("training")
                shell:
                    """
                    python {workflow.basedir}/scripts/scoring_allscores.py <(cut -f1-4 {input.input}) {input.XB} {input.SB} {input.SBref} {input.DB} {output.scored}
                    python {workflow.basedir}/scripts/add_phred.py {output.scored}
                    """
        else:
            rule scoring_mode:
                input:
                    input="input/id_{set}.{format}",
                    XB="beds/{set}/{set}{format}_SBfinal{flanksize}.bed",
                output:
                    scored="beds/{set}/output/{set}{format}_score{flanksize}.bed"
                conda:
                    "../envs/training.yml"
                container:
                    container_for("training")
                shell:
                    """
                    python {workflow.basedir}/scripts/scoring.py <(cut -f1-4 {input.input}) {input.XB} {output.scored}
                    python {workflow.basedir}/scripts/add_phred.py {output.scored}
                    """
    elif config.get("mode", "seqonly") == "seqonly":
        rule seqonly_training:
            input:
                CB="beds/{set}/{set}{format}_SBreffeatures.bed",
                SB="beds/{set}/{set}{format}_SBfeatures.bed",
                XB="beds/{set}/{set}{format}_DBfeatures.bed",
                input="input/id_{set}.{format}",
            output:
                "beds/{set}/{set}{format}_generated_models_seqonly{flanksize}.txt"
            conda:
                "../envs/training.yml"
            container:
                container_for("training")
            shell:
                """
                python {workflow.basedir}/scripts/training_SBtests.py {input.CB} {input.SB} {input.XB} {input.input} {wildcards.flanksize} {wildcards.set} > {output}
                """
else:
    rule final_table:
        input:
            matrix="beds/{set}/{set}{format}_matrix.bed",
            up="beds/{set}/{set}{format}_matrix.bedup{flanksize}",
            down="beds/{set}/{set}{format}_matrix.beddown{flanksize}",
            up_order="beds/{set}/{set}{format}_CBinput_up_order{flanksize}.txt",
            down_order="beds/{set}/{set}{format}_CBinput_down_order{flanksize}.txt",
            genome=ANNOT_DIR + "/ucsc/hg38.fa.sorted.genome",
            
        output:
            CB="beds/{set}/{set}{format}_CBfinal{flanksize}.bed",

        conda:
            "../envs/SV.yml"
        container:
            container_for("sv")
        shell:
            """
            python {workflow.basedir}/scripts/CB_final.py {input.matrix} {input.up} {input.down} {input.genome} {input.up_order} {input.down_order} {output.CB}
            """

    if config.get("mode", "training") == "training":
        rule training_mode: #Change the whole rule this should not work 
            input:
                CB="beds/{set}/{set}{format}_CBfinal{flanksize}.bed",
                SB="beds/{set}/{set}{format}_CBfinal{flanksize}.bed",
                XB="beds/{set}/{set}{format}_CBfinal{flanksize}.bed",
                input="input/id_{set}.{format}",
            output:
                "beds/{set}/{set}{format}_generated_models{flanksize}.txt"
            conda:
                "../envs/training.yml"
            container:
                container_for("training")
            shell:
                """
                python {workflow.basedir}/scripts/training.py {input.CB} {input.SB} {input.XB} {input.input} {wildcards.flanksize} {wildcards.set} > {output}
                """
    elif config.get("mode", "scoring") == "scoring":
        rule scoring_mode:
            input:
                input="input/id_{set}.{format}",
                XB="beds/{set}/{set}{format}_CBfinal{flanksize}.bed",
            output:
                scored="beds/{set}/output/{set}{format}_score{flanksize}.bed"
            conda:
                "../envs/training.yml"
            container:
                container_for("training")
            shell:
                """
                python {workflow.basedir}/scripts/scoring_CBonly.py <(cut -f1-4 {input.input}) {input.XB} {output.scored}
                python {workflow.basedir}/scripts/add_phred.py {output.scored}
                """
