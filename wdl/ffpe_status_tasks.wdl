version 1.0

task SplitStatusVcf {
    input {
        File vcf
        String tumor_id
        String comparison
        Boolean use_musical
        Int memoryGb = 1
        String qos = "preemption"
        String partition = "preemption"
        String cpuPlatform = "Intel Cascade Lake"
    }

    command <<<
        set -euo pipefail
        python /opt/fifa/src/ffpe_status.py split \
            --vcf "~{vcf}" --tumor-id-file "~{write_json(tumor_id)}" \
            --comparison "~{comparison}" \
            --first first.vcf --second second.vcf \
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
        docker : "us.gcr.io/nygc-comp-s-fd4e/fifa@sha256:33d2f3d4dcd14f1f0f284fa0319eed72841b1b717f0fc47549fa58b21115301e"
        memory: memoryGb + "GB"
        mem: memoryGb + "G"
        disks: "local-disk " + (5 * ceil(size(vcf, "GB")) + 10) + " HDD"
        runtime_minutes: "600"
        cpuPlatform : cpuPlatform
        partition: partition
        qos: qos
    }
}

task DeconstructStatusProfileRetryable {
    input {
        File vcf
        File cosmic_signatures
        String genome_build
        String tumorId
        Int memoryGb = 4
        String qos = "preemption"
        String partition = "preemption"
        String cpuPlatform = "Intel Cascade Lake"
        String outOfPreemptionsPath = "outOfPreemptions.log"
        String notOutOfMemPath = "not_oom.log"
        Int maxRestarts = 5
    }

    # Uses the tool and high-confidence setting from somatic_dna_wdl's Deconstructsig.
    String prefix = "profile.~{tumorId}.cosmic.v3.2.deconstructSigs.signatures.highconfidence"

    command <<<
        if [ -z "$SLURM_RESTART_COUNT" ]; then
            SLURM_RESTART_COUNT=0
        fi
        echo "SLURM_RESTART_COUNT: $SLURM_RESTART_COUNT"
        MAX_RESTARTS=~{maxRestarts}
        if [ "$SLURM_RESTART_COUNT" -gt "$MAX_RESTARTS" ]; then
            echo "Job has been preempted more than $MAX_RESTARTS times. Exiting."
            echo $MAX_RESTARTS > ~{outOfPreemptionsPath}
            exit 255
        fi

        rm \
        --force \
        ~{prefix}*

        set -euo pipefail
        Rscript /run_deconstructSigs.R \
        --highconf TRUE --file "~{vcf}" \
        --ref "~{genome_build}" \
        --cosmic "~{cosmic_signatures}" \
        --output "~{prefix}" \
        --samplename "~{tumorId}"
        # executes if the prior task succeeded
        returnCode=$?
        if [[ $returnCode -eq 0 ]]; then
            echo "Not OOM" > ~{notOutOfMemPath}
        fi
    >>>

    output {
        File? profile = "~{prefix}.txt"
        File? counts = "~{prefix}.counts.txt"
        File? sigInput = "~{prefix}.input.txt"
        File? reconstructed = "~{prefix}.reconstructed.txt"
        File? diff = "~{prefix}.diff.txt"
        File? notOutOfMem = "~{notOutOfMemPath}"
        File? outOfPreemptions = "~{outOfPreemptionsPath}"
    }

    runtime {
        docker : "gcr.io/nygc-public/deconstructsigs@sha256:009ddb6ed3ec2a0290a88b1e7027dd3caac1a2f5f3df3e8f68f410481d9323a3"
        memory: memoryGb + "GB"
        mem: memoryGb + "G"
        disks: "local-disk " + (2 * ceil(size(vcf, "GB")) + 10) + " HDD"
        runtime_minutes: "60"
        continueOnReturnCode : [0, 79, 137, 255]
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
        Int memoryGb = 96
        String qos = "preemption"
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
        File counts = "~{prefix}.counts.txt"
        File sigInput = "~{prefix}.input.txt"
        File reconstructed = "~{prefix}.reconstructed.txt"
        File diff = "~{prefix}.diff.txt"
    }

    runtime {
        docker : "gcr.io/nygc-public/deconstructsigs@sha256:009ddb6ed3ec2a0290a88b1e7027dd3caac1a2f5f3df3e8f68f410481d9323a3"
        memory: memoryGb + "GB"
        mem: memoryGb + "G"
        disks: "local-disk " + (2 * ceil(size(vcf, "GB")) + 10) + " HDD"
        runtime_minutes: "120"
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
        Int memoryGb = 1
        String qos = "preemption"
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
        docker : "us.gcr.io/nygc-comp-s-fd4e/fifa@sha256:33d2f3d4dcd14f1f0f284fa0319eed72841b1b717f0fc47549fa58b21115301e"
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
        Int memoryGb = 1
        String qos = "preemption"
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
        docker : "us.gcr.io/nygc-comp-s-fd4e/fifa@sha256:33d2f3d4dcd14f1f0f284fa0319eed72841b1b717f0fc47549fa58b21115301e"
        mem: memoryGb + "G"
        memory: memoryGb + "GB"
        runtime_minutes: "600"
        cpuPlatform : cpuPlatform
        partition: partition
        qos: qos
    }
}
