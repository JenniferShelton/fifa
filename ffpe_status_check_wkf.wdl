version 1.0

import "wdl/ffpe_status_wkf.wdl" as status
import "wdl/ffpe_status_tasks.wdl" as tasks

workflow FfpeStatusCheck {
    input {
        String name
        Array[File]+ vcfs
        Array[String]+ tumor_ids
        Array[File?]? fifa_filtered_vcfs
        Float similarity_threshold
        File cosmic_signatures
        String genome_build
        Boolean use_musical = false
    }

    parameter_meta {
        tumor_ids: "Tumor sample names in the VCF headers, in the same order as vcfs."
        fifa_filtered_vcfs: "Optional aligned FIFA-annotated VCFs. Use null for samples without one."
        similarity_threshold: "Cosine cutoff in [0,1] for the post-FIFA comparison."
        cosmic_signatures: "Genome-matched deconstructSigs COSMIC .rda, or a MuSiCal SBS96 reference table when use_musical is true."
        genome_build: "Genome build expected by the selected signature tool, e.g. GRCh38."
        use_musical: "Use MuSiCal SBS96 refitting. Defaults to deconstructSigs."
        pre_fifa_csv: "Left signature fractions are for VAF at least 0.40. Right fractions are for VAF below 0.40. FFPE-like status requires the right artifact fraction above 0.3 and the cosine excluding SBS2 and SBS13 below 0.8."
        post_fifa_csv: "Left signature fractions are for FIFA Real. Right fractions are for FIFA Artifact. Cosine similarity includes all fitted SBS signatures. Omitted when no annotated VCFs are supplied."
    }

    Array[Pair[File, String]] samples = zip(vcfs, tumor_ids)
    if (defined(fifa_filtered_vcfs)) {
        Array[Pair[Pair[File, String], File?]] samples_with_fifa = zip(samples, select_first([fifa_filtered_vcfs]))
    }
    scatter (i in range(length(samples))) {
        if (defined(samples_with_fifa)) {
            Array[Pair[Pair[File, String], File?]] aligned = select_first([samples_with_fifa])
            File? fifa_vcf = aligned[i].right
        }
        call status.FfpeStatus {
            input:
                vcf = samples[i].left,
                tumor_id = samples[i].right,
                fifa_filtered_vcf = fifa_vcf,
                similarity_threshold = similarity_threshold,
                cosmic_signatures = cosmic_signatures,
                genome_build = genome_build,
                use_musical = use_musical
        }
    }

    call tasks.MergeStatusReports as MergePreFifa {
        input:
            reports = FfpeStatus.pre_fifa_csv,
            comparison = "pre_fifa.~{name}"
    }

    Array[File] post_reports = select_all(FfpeStatus.post_fifa_csv)
    if (length(post_reports) > 0) {
        call tasks.MergeStatusReports as MergePostFifa {
            input:
                reports = post_reports,
                comparison = "post_fifa.~{name}"
        }
    }

    output {
        File pre_fifa_csv = MergePreFifa.csv
        File? post_fifa_csv = MergePostFifa.csv
    }
}
