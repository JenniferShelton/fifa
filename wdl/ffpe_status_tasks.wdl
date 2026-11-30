version 1.0

task SplitStatusVcf {
    input {
        File vcf
        String tumor_id
        String comparison
        String fifa_docker
        Boolean use_musical
        Int memoryGb = 2
        String qos = "compbio"
        String partition = "preemption"
        String cpuPlatform = "Intel Cascade Lake"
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
        docker : "us.gcr.io/nygc-comp-s-fd4e/fifa@sha256:fa6155db4c5c188125a7b617857692584460457567ccc92462cf4885988d1948"
        memory: memoryGb + "GB"
        mem: memoryGb + "G"
        disks: "local-disk " + (5 * ceil(size(vcf, "GB")) + 10) + " HDD"
        runtime_minutes: "600"
        cpuPlatform : cpuPlatform
        partition: partition
        qos: qos
    }
}

task DeconstructStatusProfile {
    input {
        File vcf
        File cosmic_signatures
        String genome_build
        String tumorId
        Int memoryGb = 8
        String qos = "compbio"
        String partition = "preemption"
        String cpuPlatform = "Intel Cascade Lake"
    }

    # Uses the tool and high-confidence setting from somatic_dna_wdl's Deconstructsig.
    String prefix = "profile.~{tumorId}.cosmic.v3.2.deconstructSigs.signatures.highconfidence"

    command <<<
        set -euo pipefail
        Rscript /run_deconstructSigs.R \
        --highconf TRUE --file "~{vcf}" \
        --ref "~{genome_build}" \
        --cosmic "~{cosmic_signatures}" \
        --output "~{prefix}" \
        --samplename "~{tumorId}"
    >>>

    output {
        File profile = "~{prefix}.txt"
    }

    runtime {
        docker : "us.gcr.io/nygc-comp-s-fd4e/fifa@sha256:fa6155db4c5c188125a7b617857692584460457567ccc92462cf4885988d1948"
        memory: memoryGb + "GB"
        mem: memoryGb + "G"
        disks: "local-disk " + (2 * ceil(size(vcf, "GB")) + 10) + " HDD"
        runtime_minutes: "60"
        cpuPlatform : cpuPlatform
        partition: partition
        qos: qos
    }
}

task MusicalStatusProfile {
    input {
        File vcf
        File cosmic_signatures
        File analysis_script
        String genome_build
        Int memoryGb = 8
    }

    # Uses the SigProfiler setup from somatic_dna_wdl's MusicalSig and refits SBS96.
    command <<<
        set -euo pipefail
        python /SigMatrixGen.py --vcf "~{vcf}" \
            --input-dir "$PWD/matrix" \
            --genome-build "~{genome_build}" \
            --output-prefix profile
        matrices=(matrix/output/SBS/*.SBS96.all)
        if [[ ${#matrices[@]} -ne 1 || ! -f "${matrices[0]}" ]]; then
            echo 'Expected a single SigProfiler SBS96 matrix' >&2
            exit 1
        fi
        python "~{analysis_script}" fit-musical \
        --matrix "${matrices[0]}" \
        --catalog "~{cosmic_signatures}" \
        --output profile.musical.SBS.txt
    >>>

    output {
        File profile = "profile.musical.SBS.txt"
    }

    runtime {
        docker: "gcr.io/nygc-internal-tools/musical_sig@sha256:772fd16e6f745179485d086318b7e4584bf23ba5cb1351cd83806c694db631c3"
        mem: memoryGb + "G"
        memory: memoryGb + "GB"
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
        Int memoryGb = 1
        String qos = "compbio"
        String partition = "preemption"
        String cpuPlatform = "Intel Cascade Lake"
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
        docker : "us.gcr.io/nygc-comp-s-fd4e/fifa@sha256:fa6155db4c5c188125a7b617857692584460457567ccc92462cf4885988d1948"
        memory: memoryGb + "GB"
        mem: memoryGb + "G"
        runtime_minutes: "600"
        cpuPlatform : cpuPlatform
        partition: partition
        qos: qos
    }
}

task MergeStatusReports {
    input {
        Array[File] reports
        String comparison
        String fifa_docker
        Int memoryGb = 1
        String qos = "compbio"
        String partition = "preemption"
        String cpuPlatform = "Intel Cascade Lake"
    }

    command <<<
        set -euo pipefail
        python /opt/fifa/src/ffpe_status.py merge \
            --paths-file "~{write_json(reports)}" \
            --output "~{comparison}.csv"
    >>>

    output {
        File csv = "~{comparison}.csv"
    }

    runtime {
        docker : "us.gcr.io/nygc-comp-s-fd4e/fifa@sha256:fa6155db4c5c188125a7b617857692584460457567ccc92462cf4885988d1948"
        mem: memoryGb + "G"
        memory: memoryGb + "GB"
        runtime_minutes: "600"
        cpuPlatform : cpuPlatform
        partition: partition
        qos: qos
    }
}
