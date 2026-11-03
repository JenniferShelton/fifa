version 1.0

# ================== COPYRIGHT ================================================
# New York Genome Center
# SOFTWARE COPYRIGHT NOTICE AGREEMENT
# This software and its documentation are copyright (2026) by the New York
# Genome Center. All rights are reserved. This software is supplied without
# any warranty or guaranteed support whatsoever. The New York Genome Center
# cannot be responsible for its use, misuse, or functionality.
#
#    Nico Robine (nrobine@nygenome.org)
#    Will Liao (wliao@nygenome.org)
#    Valentina Grether
#    Zoe R. Goldstein (zgoldstein@nygenome.org)
#    Jennifer M Shelton (jshelton@nygenome.org)
#    Timothy R. Chu (tchu@nygenome.org)
#    William F. Hooper (whooper@nygenome.org)
#    Heather Geiger (hgeigher @nygenome.org)
#    André Corvelo (acorvelo@nygenome.org)
#    Rachel Martini 
#    Melissa B. Davis
# 
#
# ================== /COPYRIGHT ===============================================

# Workflow from https://www.biorxiv.org/content/10.64898/2026.03.10.710815v1
# An explainable boosting machine model for identifying artifacts caused by formalin-fixed paraffin embedding
import "wdl/wdl_structs.wdl"
import "wdl/prediction_only_wkf.wdl" as predictionSubWkf
import "wdl/fifa.wdl" as fifaTasks


workflow PredictionWkfs {
    input {
        Array[File] extractedFeatures
        Array[String] sampleIds
        String projectId
        Array[IndexedVcf] vcfs
        IndexedReference referenceFa
        Array[File]? optionalRnaFiles
        Array[File] models
        String modelName = "merged"
        # resources
        String qos = "compbio"
        String partition = "cpu"
        String cpuPlatform = "Intel Cascade Lake"
    }
    Array[File] rnaFiles = select_first([optionalRnaFiles, []])
    if (length(models) > 1) {
        call fifaTasks.Merge {
            input:
                pickles = models,
                mergedModelId = modelName,
                modelPath = "~{modelName}.pkl",
                qos = qos,
                partition = partition,
                cpuPlatform = cpuPlatform
        }
    }
    File mergedModel = select_first([Merge.model, models[0]])
    scatter (i in range(length(vcfs))) {
        if (defined(optionalRnaFiles)) {
            call predictionSubWkf.PredictionWkf as rnaPredictionWkfWkf {
                input:
                    extractedFeatures = extractedFeatures[i],
                    sampleId = sampleIds[i],
                    projectId = projectId,
                    vcf = vcfs[i],
                    optionalRnaFile = rnaFiles[i],
                    model = mergedModel, 
                    referenceFa = referenceFa,
                    qos = qos,
                    partition = partition,
                    cpuPlatform = cpuPlatform
            }
        }
        if (!defined(optionalRnaFiles)) {
            call predictionSubWkf.PredictionWkf {
                input:
                    extractedFeatures = extractedFeatures[i],
                    sampleId = sampleIds[i],
                    projectId = projectId,
                    vcf = vcfs[i],
                    model = mergedModel,
                    referenceFa = referenceFa,
                    qos = qos,
                    partition = partition,
                    cpuPlatform = cpuPlatform
            }
        }
        File fifaVcfRun = select_first([rnaPredictionWkfWkf.fifaVcf, PredictionWkf.fifaVcf])
        File fifaCsvRun = select_first([rnaPredictionWkfWkf.fifaCsv, PredictionWkf.fifaCsv])
    }
    output {
        Array[File] fifaVcf = fifaVcfRun
        Array[File] fifaCsv = fifaCsvRun
        File model = mergedModel
    }
}
