suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(data.table)
  source(snakemake@params$helpful_math)})

### files from snakemake
varInt_files = snakemake@input$variantsInt %>% strsplit(" ")
bgVarInt_files = snakemake@input$bgVariantsInt %>% strsplit(" ")
GWASVar_file = snakemake@input$variantsMerged
thresholdSpan = fread(snakemake@input$thresholdSpan, sep="\t")
bgVarCount_total = readLines(snakemake@input$bgVarCount) %>% as.numeric()
biosamples = snakemake@params$biosamples %>% strsplit(" ") %>% unlist()
traitGroups = snakemake@params$traitGroups %>% strsplit(" ") %>% unlist()
p_threshold = snakemake@params$thresholdPval %>% as.numeric()
method_this = snakemake@wildcards$method
biosample_name = snakemake@wildcards$biosample # group or single name
out_file = snakemake@output$res 

### create dataframe with the following columns: threshold,biosample[/group],trait,nVariantsOverlappingEnhancers,nVariantsTotal,nCommonVariantsOverlappingEnhancers,nCommonVariantsTotal

## get nVariantsTotal  (number of variants per trait)
var = fread(GWASVar_file, sep="\t", header=TRUE) # chr,start,end,rsid,CredibleSet,trait 
var = dplyr::select(var, -c(rsid, CredibleSet)) %>% distinct() %>% group_by(trait) %>% summarize(nVariantsTotal=n())

# A coordinate passes iff its best nonmissing score across all samples
# reaches the threshold. Project before binding the large intersections.
best_scores <- function(files, keys) {
    hits <- rbindlist(lapply(files, fread, sep = "\t", select = c(keys, "predScore")))
    hits[!is.na(predScore), .(score = if (.N) max(predScore) else numeric()), by = keys]
}

# left.open counts strictly smaller scores, so ties at the cutoff pass.
thresholds <- thresholdSpan$threshold
count_passing <- function(scores) {
    length(scores) - findInterval(thresholds, sort(scores), left.open = TRUE)
}

coords <- c("varChr", "varStart", "varEnd")
bg_counts <- count_passing(best_scores(bgVarInt_files, coords)$score)
hits <- best_scores(varInt_files, c(coords, "trait"))

# Retain input threshold order (including repeats) and dplyr's trait order.
# Zero-hit traits were absent from the original per-threshold summaries.
res <- as_tibble(hits) %>%
    group_by(trait) %>%
    summarize(nVariantsOverlappingEnhancers = list(count_passing(score)), .groups = "drop") %>%
    unnest_longer(nVariantsOverlappingEnhancers, indices_to = "step", ptype = integer()) %>%
    filter(nVariantsOverlappingEnhancers > 0) %>%
    arrange(step) %>%
    mutate(nCommonVariantsOverlappingEnhancers = bg_counts[step],
           threshold = thresholds[step]) %>%
    select(-step) %>%
    left_join(var, by = "trait") %>%
    mutate(nCommonVariantsTotal = bgVarCount_total,
           recall = nVariantsOverlappingEnhancers/nVariantsTotal,
           enrichment = recall/(nCommonVariantsOverlappingEnhancers/nCommonVariantsTotal),
           biosample = biosample_name,
           method = method_this,
           biosampleGroup = length(biosamples) > 1,
           traitGroup = trait %in% traitGroups)

res = add_enrichment_statistics(res, p_threshold)
res = add_recall_overlap_statistics(res, p_threshold)

fwrite(res, file=out_file, sep="\t", quote=F, row.names=F, col.names=T)
