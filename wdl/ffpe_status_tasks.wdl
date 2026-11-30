version 1.0

task SplitStatusVcf {
    input {
        File vcf
        String tumor_id
        String comparison
        String fifa_docker
        Boolean use_musical
    }

    command <<<
        set -euo pipefail
        python /opt/fifa/src/ffpe_status.py split \
            --vcf "~{vcf}" --tumor-id-file "~{write_json(tumor_id)}" \
            --comparison "~{comparison}" --first first.vcf --second second.vcf \
            --counts sbs_counts.json
        if ~{true="true" false="false" use_musical}; then
            cp /opt/fifa/src/ffpe_status.py ffpe_status.py
        fi
    >>>

    output {
        Array[File] groups = ["first.vcf", "second.vcf"]
        Array[Int] sbs_counts = read_json("sbs_counts.json")
        File? analysis_script = "ffpe_status.py"
    }

    runtime {
        docker: fifa_docker
        mem: "2G"
        memory: "2 GB"
        disks: "local-disk " + (5 * ceil(size(vcf, "GB")) + 10) + " HDD"
    }
}

task DeconstructStatusProfile {
    input {
        File vcf
        File cosmic_signatures
        String genome_build
    }

    # Uses the tool and high-confidence setting from somatic_dna_wdl's Deconstructsig.
    String prefix = "profile.cosmic.v3.2.deconstructSigs.signatures.highconfidence"

    command <<<
        set -euo pipefail
        Rscript /run_deconstructSigs.R --highconf TRUE --file "~{vcf}" \
            --ref "~{genome_build}" --cosmic "~{cosmic_signatures}" \
            --output "~{prefix}" --samplename profile
    >>>

    output {
        File profile = "~{prefix}.txt"
    }

    runtime {
        docker: "gcr.io/nygc-public/deconstructsigs@sha256:009ddb6ed3ec2a0290a88b1e7027dd3caac1a2f5f3df3e8f68f410481d9323a3"
        mem: "8G"
        memory: "8 GB"
        disks: "local-disk " + (2 * ceil(size(vcf, "GB")) + 10) + " HDD"
        runtime_minutes: "60"
    }
}

task MusicalStatusProfile {
    input {
        File vcf
        File cosmic_signatures
        File analysis_script
        String genome_build
    }

    # Uses the SigProfiler setup from somatic_dna_wdl's MusicalSig and refits SBS96.
    command <<<
        set -euo pipefail
        python /SigMatrixGen.py --vcf "~{vcf}" --input-dir "$PWD/matrix" \
            --genome-build "~{genome_build}" --output-prefix profile
        matrices=(matrix/output/SBS/*.SBS96.all)
        if [[ ${#matrices[@]} -ne 1 || ! -f "${matrices[0]}" ]]; then
            echo 'Expected a single SigProfiler SBS96 matrix' >&2
            exit 1
        fi
        python "~{analysis_script}" fit-musical --matrix "${matrices[0]}" \
            --catalog "~{cosmic_signatures}" --output profile.musical.SBS.txt
    >>>

    output {
        File profile = "profile.musical.SBS.txt"
    }

    runtime {
        docker: "gcr.io/nygc-internal-tools/musical_sig@sha256:772fd16e6f745179485d086318b7e4584bf23ba5cb1351cd83806c694db631c3"
        mem: "8G"
        memory: "8 GB"
        disks: "local-disk " + (2 * ceil(size(vcf, "GB")) + 16) + " HDD"
        runtime_minutes: "500"
    }
}

task CompareStatusProfiles {
    input {
        String tumor_id
        String comparison
        Float similarity_threshold
        File? first
        File? second
        String fifa_docker
    }

    command <<<
        set -euo pipefail
        args=()
        first="~{default="" first}"
        second="~{default="" second}"
        if [[ -n "$first" ]]; then args+=(--first "$first"); fi
        if [[ -n "$second" ]]; then args+=(--second "$second"); fi
        python /opt/fifa/src/ffpe_status.py compare \
            --tumor-id-file "~{write_json(tumor_id)}" --comparison "~{comparison}" \
            --threshold "~{similarity_threshold}" --output "~{comparison}.csv" \
            "${args[@]}"
    >>>

    output {
        File csv = "~{comparison}.csv"
    }

    runtime {
        docker: fifa_docker
        mem: "1G"
        memory: "1 GB"
    }
}

task MergeStatusReports {
    input {
        Array[File] reports
        String comparison
        String fifa_docker
    }

    command <<<
        set -euo pipefail
        python /opt/fifa/src/ffpe_status.py merge \
            --paths-file "~{write_json(reports)}" --output "~{comparison}.csv"
    >>>

    output {
        File csv = "~{comparison}.csv"
    }

    runtime {
        docker: fifa_docker
        mem: "1G"
        memory: "1 GB"
    }
}
