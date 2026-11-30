version 1.0

import "ffpe_status_tasks.wdl" as tasks

workflow FfpeStatus {
    input {
        File vcf
        String tumor_id
        File? fifa_filtered_vcf
        File? musical_analysis_script = "fake.py"
        Float similarity_threshold
        File cosmic_signatures
        String genome_build
        Boolean use_musical = false
    }

    scatter (comparison in ["pre_fifa", "post_fifa"]) {
        if (comparison == "pre_fifa" || defined(fifa_filtered_vcf)) {
            call tasks.SplitStatusVcf {
                input:
                    vcf = if comparison == "pre_fifa" then vcf else select_first([fifa_filtered_vcf]),
                    tumor_id = tumor_id,
                    comparison = comparison,
                    use_musical = use_musical
            }

            scatter (group in zip(SplitStatusVcf.groups, SplitStatusVcf.sbs_counts)) {
                if (group.right > 0 && !use_musical) {
                    call tasks.DeconstructStatusProfileRetryable {
                        input:
                            vcf = group.left,
                            tumorId = "~{tumor_id}.~{comparison}",
                            cosmic_signatures = cosmic_signatures,
                            genome_build = genome_build
                    }
                    if (!defined(DeconstructStatusProfileRetryable.notOutOfMem)) {
                        call tasks.DeconstructStatusProfile {
                            input:
                                vcf = group.left,
                                tumorId = "~{tumor_id}.~{comparison}",
                                cosmic_signatures = cosmic_signatures,
                                genome_build = genome_build
                        }
                    }
                    File runProfile = select_first([DeconstructStatusProfile.profile, DeconstructStatusProfileRetryable.profile])
                }
                if (group.right > 0 && use_musical) {
                    call tasks.MusicalStatusProfile {
                        input:
                            vcf = group.left,
                            cosmic_signatures = cosmic_signatures,
                            genome_build = genome_build,
                            analysis_script = select_first([musical_analysis_script])
                    }
                }
                File? profile = if use_musical then MusicalStatusProfile.profile else runProfile
            }

            call tasks.CompareStatusProfiles {
                input:
                    tumor_id = tumor_id,
                    comparison = comparison,
                    similarity_threshold = similarity_threshold,
                    first = profile[0],
                    second = profile[1]
            }
        }
    }

    output {
        File pre_fifa_csv = select_first([CompareStatusProfiles.csv[0]])
        File? post_fifa_csv = CompareStatusProfiles.csv[1]
    }
}
