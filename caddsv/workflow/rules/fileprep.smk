import os
gpu_available = bool(os.environ.get("CUDA_VISIBLE_DEVICES"))
segmentnt_model_dir = config.get("segmentnt_model_dir", os.path.join(ANNOT_DIR, "segment_nt"))

if config["sequence_model"]:
    rule prep_files:
        input:
            bed="input/id_{set}.{format}",
            genome=ANNOT_DIR + "/ucsc/hg38.fa.bgz"
        conda:
            "../envs/preprocessing.yml"
        container:
            container_for("preprocessing")
        output:
            CB="beds/{set}/{set}{format}_CBinput.bed",
            SB="beds/{set}/{set}{format}_SBinput.bed",
            SB2="beds/{set}/{set}{format}_SBrefinput.bed"
        shell:
            """
            mkdir -p beds/{wildcards.set}

            python {workflow.basedir}/scripts/retrieve_seq_for_nt.py <(bash {workflow.basedir}/scripts/input_{wildcards.format}_preprocessing.sh {input.bed}) {input.genome} > {output.SB}
            python {workflow.basedir}/scripts/retrieve_seq_for_ref.py <(bash {workflow.basedir}/scripts/input_{wildcards.format}_preprocessing.sh {input.bed}) {input.genome} > {output.SB2}
            cut -f1,2,3,4 {output.SB} > {output.CB}
            """
else:
    rule prep_files:
        input:
            bed="input/id_{set}.{format}",
            preprocess=workflow.basedir + "/scripts/input_{format}_preprocessing.sh"
        conda:
            "../envs/preprocessing.yml"
        container:
            container_for("preprocessing")
        output:
            CB="beds/{set}/{set}{format}_CBinput.bed"
        shell:
            """
            # Match sequence preparation's chromosome and SV filters for direct workflow inputs.
            bash {input.preprocess:q} {input.bed:q} |
                awk 'BEGIN {{OFS="\\t"}}
                    !/^chr/ {{$1="chr" $1}}
                    $1 ~ /^chr([1-9]|1[0-9]|2[0-2]|X|Y)$/ && $4 ~ /^(DEL|DUP|INS|INV)$/ {{
                        if ($2 !~ /^[0-9]+$/ || $3 !~ /^[0-9]+$/) {{
                            print "Invalid coordinates on input record " NR > "/dev/stderr"
                            exit 1
                        }}
                        print $1, int($2), int($3), $4
                    }}' > {output.CB:q}
            """

rule flanks:
    input:
        CB="beds/{set}/{set}{format}_CBinput.bed",
        genome=ANNOT_DIR + "/ucsc/hg38.fa.sorted.genome",
    conda:
        "../envs/SV.yml"
    container:
        container_for("sv")
    params:
        tmp_prefix="beds/{set}/{set}{format}_CBinput_flank_tmp",
        tmpup_sorted="beds/{set}/{set}{format}_CBinput.bedup_sorted_tmp",
        tmpdown_sorted="beds/{set}/{set}{format}_CBinput.beddown_sorted_tmp",
        flanksize=config["flank"],
    output:
        up="beds/{set}/{set}{format}_CBinput.bedup{flanksize}",
        down="beds/{set}/{set}{format}_CBinput.beddown{flanksize}",
        up_order=temp("beds/{set}/{set}{format}_CBinput_up_order{flanksize}.txt"),
        down_order=temp("beds/{set}/{set}{format}_CBinput_down_order{flanksize}.txt"),
    shell:
        """
        # Partition both sides in one pass. BEDTools handles the ordinary records,
        # including its special handling of zero-length insertions.
        prefix={params.tmp_prefix:q}
        : > "$prefix.up"
        : > "$prefix.down"
        : > "$prefix.up_edge"
        : > "$prefix.down_edge"
        awk -v prefix="$prefix" 'BEGIN{{OFS="\t"}}
            FILENAME == ARGV[1] {{size[$1]=$2; next}}
            {{
                id=FNR-1
                # BEDTools expands a zero-length BED record by one base on each side.
                point=($2 == $3)
                if ($2 == 0 || (point && $2 == 1)) print $1,0,1,$4,id > (prefix ".up_edge")
                else print $0,id > (prefix ".up")
                if (($1 in size) && ($3 == size[$1] || (point && $3 == size[$1]-1)))
                    print $1,size[$1]-1,size[$1],$4,id > (prefix ".down_edge")
                else print $0,id > (prefix ".down")
            }}' {input.genome:q} {input.CB:q}

        bedtools flank -i "$prefix.up" -g {input.genome:q} -l {params.flanksize} -r 0 |
            sort -k1,1 -k2,2n -k3,3n -k5,5n - "$prefix.up_edge" > {params.tmpup_sorted}
        cut -f1-4 {params.tmpup_sorted} > {output.up}
        cut -f5 {params.tmpup_sorted} > {output.up_order}

        bedtools flank -i "$prefix.down" -g {input.genome:q} -l 0 -r {params.flanksize} |
            sort -k1,1 -k2,2n -k3,3n -k5,5n - "$prefix.down_edge" > {params.tmpdown_sorted}
        cut -f1-4 {params.tmpdown_sorted} > {output.down}
        cut -f5 {params.tmpdown_sorted} > {output.down_order}

        rm "$prefix.up" "$prefix.down" "$prefix.up_edge" "$prefix.down_edge" {params.tmpup_sorted} {params.tmpdown_sorted}
        """
if config["sequence_model"]:
    rule run_nt_script_ref:
        input:
            "beds/{set}/{set}{format}_SBrefinput.bed"
        conda:
            "../envs/NT.yml"
        container:
            container_for("nt")
        resources:
            gpu=1 if gpu_available else 0,
            mem_gb=200
        params:
            segmentnt_model=segmentnt_model_dir
        output:
            "beds/{set}/{set}{format}_SBrefprobabilities.h5"
        shell:
            """
            if [ -d "{params.segmentnt_model}" ]; then
                export SEGMENTNT_MODEL="{params.segmentnt_model}"
                export SEGMENTNT_LOCAL_FILES_ONLY=1
            fi
            python {workflow.basedir}/scripts/run_segmentNT.py {input} {output}
            """

    rule run_nt_script:
        input:
            "beds/{set}/{set}{format}_SBinput.bed"
        conda:
            "../envs/NT.yml"
        container:
            container_for("nt")
        resources:
            gpu=1 if gpu_available else 0,
            mem_gb=200
        params:
            segmentnt_model=segmentnt_model_dir
        output:
            "beds/{set}/{set}{format}_SBprobabilities.h5"
        shell:
            """
            if [ -d "{params.segmentnt_model}" ]; then
                export SEGMENTNT_MODEL="{params.segmentnt_model}"
                export SEGMENTNT_LOCAL_FILES_ONLY=1
            fi
            python {workflow.basedir}/scripts/run_segmentNT.py {input} {output}
            """


    rule SB_features_generation:
        input:
            coordinates="beds/{set}/{set}{format}_SBinput.bed",
            probabilities="beds/{set}/{set}{format}_SBprobabilities.h5",
            refprobabilities="beds/{set}/{set}{format}_SBrefprobabilities.h5"
        conda:
            "../envs/NT.yml"
        container:
            container_for("nt")
        output:
            SB = "beds/{set}/{set}{format}_SBfeatures.bed",
            SBref = "beds/{set}/{set}{format}_SBreffeatures.bed"
        shell:
            """
            python {workflow.basedir}/scripts/SB_features_df_generator.py {input.coordinates} {input.probabilities} > {output.SB}
            python {workflow.basedir}/scripts/SB_features_df_generator.py {input.coordinates} {input.refprobabilities} > {output.SBref}
            """


    rule DB_features_generation:
        input:
            coordinates="beds/{set}/{set}{format}_SBinput.bed",
            probabilities="beds/{set}/{set}{format}_SBprobabilities.h5",
            coordinates_ref="beds/{set}/{set}{format}_SBrefinput.bed",
            probabilities_ref="beds/{set}/{set}{format}_SBrefprobabilities.h5",
            SB = "beds/{set}/{set}{format}_SBfeatures.bed",
            SBref = "beds/{set}/{set}{format}_SBreffeatures.bed"
        conda:
            "../envs/NT.yml"
        container:
            container_for("nt")
        output:
            DB = "beds/{set}/{set}{format}_DBfeatures.bed"
        shell:
            """
            python {workflow.basedir}/scripts/DB_features_df_generator.py \
        {input.coordinates} {input.probabilities} \
        {input.coordinates_ref} {input.probabilities_ref} > {output.DB}


            """
