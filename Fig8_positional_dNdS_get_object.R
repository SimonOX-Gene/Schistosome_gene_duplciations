
# In this script we will take the NEB results from PAML and use them to get an object that will allow us to plot the dN/dS per position on the alphafold model (that will be done in a different python script).

# read libraries
library(dplyr)
library(seqinr)
library(ggplot2)
library(bio3d)
library(rgl)
library(NGLVieweR)
library(RColorBrewer)
library(ggmsa)
library(Biostrings)
library(pwalign)

# This function provides the object of interest. It requires the following:
# A) The alignment file with the gene of interest
# B) The NEB txt file "Naive Empirical Bayes (NEB) probabilities for 3 classes & postmean_w & P(w>1)"
 # # I get the neb file by manually passing the results forom the rst file from PAML



map_dnds_from_alignment <- function(aln_file,
                                    neb_file,
                                    ref_id,
                                    qry_id) {
  stopifnot(file.exists(aln_file), file.exists(neb_file))
  
  # Read alignment
  aln <- seqinr::read.alignment(aln_file, format = "clustal")
  
  # Alignment matrix: rows = sequences, cols = alignment positions
  seqs <- as.character(aln$seq)
  mat <- do.call(rbind, strsplit(seqs, ""))
  aln_pos <- seq_len(ncol(mat))
  
  # Find reference and query rows
  ref_i <- match(ref_id, aln$nam)
  qry_i <- match(qry_id, aln$nam)
  
  if (is.na(ref_i)) stop("ref_id not found in alignment: ", ref_id)
  if (is.na(qry_i)) stop("qry_id not found in alignment: ", qry_id)
  
  ref_chars <- mat[ref_i, ]
  qry_chars <- mat[qry_i, ]
  
  # Residue numbering ignoring gaps
  ref_pos <- ifelse(ref_chars == "-", NA, cumsum(ref_chars != "-"))
  qry_pos <- ifelse(qry_chars == "-", NA, cumsum(qry_chars != "-"))
  
  map_df <- data.frame(
    aln_pos = aln_pos,
    ref_aa  = ref_chars,
    ref_pos = ref_pos,
    qry_aa  = qry_chars,
    qry_pos = qry_pos,
    stringsAsFactors = FALSE
  )
  
  # Keep only columns with no gaps in any sequence
  keep_cols <- apply(mat, 2, function(x) all(x != "-"))
  map_df_kept <- map_df[keep_cols, , drop = FALSE]
  map_df_kept$row_index <- seq_len(nrow(map_df_kept))
  
  # Read dNdS output
  neb <- read.table(
    neb_file,
    header = FALSE,
    stringsAsFactors = FALSE
  )
  
  colnames(neb) <- c(
    "site",
    "aa",
    "class1",
    "class2",
    "class3",
    "rubbish",
    "best_model",
    "postmean_w",
    "P_w_gt_1"
  )
  
  # Merge dNdS values onto retained alignment sites
  map_df_kept_merged <- dplyr::left_join(
    map_df_kept,
    neb,
    by = c("row_index" = "site")
  )
  
  # Map retained-site dNdS values back onto the query sequence positions
  final_df <- dplyr::left_join(
    map_df,
    map_df_kept_merged,
    by = "qry_pos"
  ) |>
    dplyr::select(qry_pos, qry_aa.x, postmean_w, P_w_gt_1) |>
    dplyr::filter(!is.na(qry_pos))
  
  # get sequence to submit to alphafold etc
  qry_seq_no_gaps<- paste(qry_chars[qry_chars != "-"], collapse = "")
  
  
  return(list(
    aln = aln,
    map_df = map_df,
    map_df_kept = map_df_kept,
    map_df_kept_merged = map_df_kept_merged,
    final_df = final_df,
    seq = qry_seq_no_gaps
  ))
}



# Example use:

rst_subset_178648_sspi.7960 <- map_dnds_from_alignment(
  aln_file = "C:/Users/newc6127/Desktop/Post-Doc/Code/Sandbox/duplication_correlation/Andres_dNdS_results/178648_sspi.7960.faa_dir_plexin_inparalogue/178648_sspi.7960.faa.aln", # alignment file
  neb_file = "C:/Users/newc6127/Desktop/Post-Doc/Code/Sandbox/duplication_correlation/rst_subset_178648_sspi.7960.faa_dir_plexin_inparalogue.txt", # NEB text file
  ref_id = "sh.8947", # 
  qry_id = "sm.9769" # 
)


write.csv(rst_subset_178648_sspi.7960$final_df,
          "rst_subset_178648_sspi.7960.csv")


################################################

# I now want to know if the regions under positive selection are also impacting the sites that share homology with the plexin domains 
# To do this I will use supplementary file 7 in the subtelomeric paper, where they have an alignment file of some plexin domain containing schisto genes and sema / plexin domains in other species

# So I need to give each location in the supplementary file 7 alignment file a dN/dS (or P(W) > 1) value based on the NEB results.
# I can do this by:
 # A) give each position an index number (including the dashes) - this is the reference position
 # B) give each aa for the gene of interest another index number (without dashes) - this is the absolute position.
 # C) merge by absolute position with the results from my function above.

  # Now I have the positions and their dN/dS values. The next step is to define the regions of homology to the sema domains and plexin domains etc...
  # Given that the alignment looks good (consistent across lots of species), I can just take ALL locations with a valid alignment (not a dash).
  # This will give me the regions that show somme conservation. I can then simply ask if there are sites under positive selection in the conserved domains

#



# function for turning the alignment from the subtel paper to sequences
ungap_alignment <- function(aln_file, output_file = NULL) {
  # Read alignment
  aln <- seqinr::read.alignment(aln_file, format = "fasta")
  
  # Remove gaps from sequences
  ungapped_seqs <- gsub("-", "", aln$seq)
  
  # Create output filename if not provided
  if (is.null(output_file)) {
    output_file <- sub("(\\.[^.]+)?$", "_ungapped.fasta", aln_file)
  }
  
  # Write ungapped sequences to FASTA
  seqinr::write.fasta(
    sequences = as.list(ungapped_seqs),
    names = aln$nam,
    file.out = output_file
  )
  
  return(output_file)
}

# get the sequences that were found in the subtelomeric paper.
ungap_alignment("supp_file_7_subtelomeric_paper_modified_to_only_include_NON_PLEXIN.txt")

# Now I can realign them to our sequences of interest!
#
get_positions_subtelomeric_paper_info <- function(aln_file, ref_seq_name) {
  # Read alignment
  aln <- seqinr::read.alignment(aln_file, format = "fasta")
  
  # Alignment matrix: rows = sequences, cols = alignment positions
  seqs <- as.character(aln$seq)
  mat <- do.call(rbind, strsplit(seqs, ""))
  aln_pos <- seq_len(ncol(mat))
  
  # Find the reference sequence index from its name
  ref_seq <- match(ref_seq_name, aln$nam)
  
  # Check that the sequence exists
  if (is.na(ref_seq)) {
    stop(
      paste0(
        "Sequence name '", ref_seq_name,
        "' not found in alignment.\nAvailable names:\n",
        paste(aln$nam, collapse = ", ")
      )
    )
  }
  
  # Extract reference sequence
  ref_aa <- mat[ref_seq, ]
  
  # Absolute positions:
  # count only non-gap residues
  absolute_position <- cumsum(ref_aa != "-")
  
  # Set gaps to NA
  absolute_position[ref_aa == "-"] <- NA
  
  # Ungapped sequence for gene of interest
  ungapped_seq <- paste(ref_aa[ref_aa != "-"], collapse = "")
  
  # Build dataframe
  position_df <- data.frame(
    ref_position = aln_pos,
    absolute_position = absolute_position,
    aa = ref_aa,
    stringsAsFactors = FALSE
  )
  
  return(list(
    aln = aln,
    seqs = seqs,
    mat = mat,
    aln_pos = aln_pos,
    position_df = position_df,
    ungapped_seq = ungapped_seq
  ))
}



# Then this will give me all the positions in the alignment that contain at least 1 non-gap (which I will define as conserved regions)
# Note that the input for this is the alignment file with all of the plexin domain containing genes in schisto removed (so only contains the domains that aligned to them)
aligned_positions <- function(aln_file) {
  # Read alignment
  aln <- seqinr::read.alignment(aln_file, format = "fasta")
  
  # Alignment matrix
  seqs <- as.character(aln$seq)
  mat <- do.call(rbind, strsplit(seqs, ""))
  
  # Logical vector:
  # TRUE if at least one sequence has a non-gap character
  keep <- apply(mat, 2, function(col) any(col != "-"))
  
  # Data frame of valid alignment positions
  df <- data.frame(
    ref_position = which(keep),
    stringsAsFactors = FALSE
  )
  
  return(df)
}

# get conserved sites that aligned to the plexin domain containing genes
res_conserved<- aligned_positions("ALIGNMENT_sequences_from_supp_file_7_subtelomeric_but_our_plexins_PLEXINS_REMOVED.fa.txt")


#########################################################################################



# Now I can run it for each plexin of interest

# 175768_sspi.5080_sm.9848
result_175768_sspi.5080_sm.9848_alignment <- get_positions_subtelomeric_paper_info(
  aln_file = "ALIGNMENT_sequences_from_supp_file_7_subtelomeric_but_our_plexins.fa",
  ref_seq_name = "175768_sspi.5080_sm.9848"
)


alignment_with_dnds_175768_sspi.5080_sm.9848 <- result_175768_sspi.5080_sm.9848_alignment$position_df %>%
  left_join(rst_subset_175768_sspi.5080$final_df,
            by = c("absolute_position" = "qry_pos"))%>%
  mutate(homology_group = "175768_sspi.5080")%>%
  mutate(conserved = ifelse(absolute_position %in% res_conserved$ref_position, TRUE, FALSE))

selection_in_conserved_sites_175768_sspi.5080_sm.9848 <- alignment_with_dnds_175768_sspi.5080_sm.9848 %>%
  #filter(absolute_position %in% res_conserved$ref_position) %>%
  filter(P_w_gt_1 >= 0.95) %>%
  mutate(conserved = ifelse(absolute_position %in% res_conserved$ref_position, TRUE, FALSE))


View(selection_in_conserved_sites_175768_sspi.5080_sm.9848)

## 74613_sbov.1354_Smp_349740
result_74613_sbov.1354_Smp_349740_alignment <- get_positions_subtelomeric_paper_info(
  aln_file = "ALIGNMENT_sequences_from_supp_file_7_subtelomeric_but_our_plexins.fa",
  ref_seq_name = "74613_sbov.1354_Smp_349740"
)


alignment_with_dnds_74613_sbov.1354_Smp_349740 <- result_74613_sbov.1354_Smp_349740_alignment$position_df %>%
  left_join(rst_subset_74613_sbov.1354_inparalogue_plexin_with_SEMA_alignment_Smp_349740$final_df,
            by = c("absolute_position" = "qry_pos")) %>%
  mutate(homology_group = "74613_sbov.1354")%>%
  mutate(conserved = ifelse(absolute_position %in% res_conserved$ref_position, TRUE, FALSE))

selection_in_conserved_sites_74613_sbov.1354_Smp_349740 <- alignment_with_dnds_74613_sbov.1354_Smp_349740 %>%
  #filter(absolute_position %in% res_conserved$ref_position) %>%
  filter(P_w_gt_1 >= 0.95) %>%
  mutate(conserved = ifelse(absolute_position %in% res_conserved$ref_position, TRUE, FALSE))

##

result_178648_sspi.7960_alignment <- get_positions_subtelomeric_paper_info(
  aln_file = "ALIGNMENT_sequences_from_supp_file_7_subtelomeric_but_our_plexins.fa",
  ref_seq_name = "178648_sspi.7960_sm.8344"
)


alignment_with_dnds_178648_sspi.7960 <- result_178648_sspi.7960_alignment$position_df %>%
  left_join(rst_subset_178648_sspi.7960$final_df,
            by = c("absolute_position" = "qry_pos")) %>%
  mutate(homology_group = "178648_sspi.7960") %>%
  mutate(conserved = ifelse(absolute_position %in% res_conserved$ref_position, TRUE, FALSE))

selection_in_conserved_sites_178648_sspi.7960 <- alignment_with_dnds_178648_sspi.7960 %>%
  filter(P_w_gt_1 >= 0.95) %>%
  mutate(conserved = ifelse(absolute_position %in% res_conserved$ref_position, TRUE, FALSE))

##



plexin_subtelomeric_paper_sup_fig9<- read.csv("C:/Users/newc6127/Desktop/Post-Doc/Code/Sandbox/duplication_correlation/plexin_containing_subtelomeric_domain_paper.csv") %>%
  mutate(gene = sub("\\..", "", plextrin_containing)) %>%
  distinct(gene)

dNdS_global_smansoni_rodhaini<- read.csv("C:/Users/newc6127/Desktop/Post-Doc/Code/Sandbox/duplication_correlation/Andres_Global_dNdS_smansoni_rodhaini_groups.csv", header = F) %>%
  mutate(dNdS = as.numeric(sub(",", "\\.", V20)))%>%
  dplyr::select(V1, dNdS)

# There are just two inparalogue plexin group with dNdS analysis (so just two groups that we could assign a homology group to within platyhelminths)
View(inparalogues %>%
       filter(V3 %in% plexin_subtelomeric_paper_sup_fig9$gene) %>%
       distinct(V1) %>%
       mutate(simple_V1 = sub("\\..*", "", V1)) %>%
       filter(simple_V1 %in% mutate(dNdS_global_inparalogues, simple_V1 = sub("\\..*", "", V1))$simple_V1) %>%
       distinct(simple_V1)
)

# Now look at the smansoni rodhaini
View(smansoni_srod_inparalogues %>%
       filter(V3 %in% plexin_subtelomeric_paper_sup_fig9$gene) %>%
       distinct(V1, .keep_all = T) %>%
       mutate(simple_V1 = sub("\\..*", "", V1)) %>%
       filter(simple_V1 %in% mutate(dNdS_global_smansoni_rodhaini, simple_V1 = sub("\\..*", "", V1))$simple_V1) %>%
       distinct(simple_V1, .keep_all = T)
)



# Bottom line is that these are the three groups I have info on.

##########################################################################################################################


# So I can just merge the sites under positive selection in these groups


three_plexin_merge<- rbind(alignment_with_dnds_178648_sspi.7960,
                           alignment_with_dnds_74613_sbov.1354_Smp_349740,
                           alignment_with_dnds_175768_sspi.5080_sm.9848)


# Are any sites under positve selection in multiple groups?
# There are 11 sites that are under positive selection in more than one homology group. None of them are in the regions aligning to the plexin-like domains
# Note that overall there is only 44 unique sites under selection - so these 11 sites represent a quarter of all sites under selection
# Of these 44 sites, only 5 are found within conserved regions. Although some are very close to a CxWC motif

View(
  three_plexin_merge %>%
  filter(P_w_gt_1 >= 0.95) %>%
  group_by(ref_position) %>%
  filter(n() > 1) %>%
    distinct(ref_position, .keep_all = T)
)

total_unique_sites_under_positive_selection <- length(three_plexin_merge %>%
                                                        filter(P_w_gt_1 >= 0.95) %>% # filter for sites under positive selection
                                                        distinct(ref_position) %>% # one row per site
                                                        pull(ref_position))

shared_sites_under_positive_selection<- length(  three_plexin_merge %>%
                                                   filter(P_w_gt_1 >= 0.95) %>%
                                                   group_by(ref_position) %>%
                                                   filter(n() > 1) %>%
                                                   distinct(ref_position) %>%
                                                   pull(ref_position))

three_plexin_merge_shared <- three_plexin_merge %>%
  filter(P_w_gt_1 >= 0.95) %>%
  group_by(ref_position) %>%
  mutate(count = n()) %>%
  ungroup() %>%
  mutate(shared = ifelse(count > 1, "Shared", "Not shared")) %>%
  distinct(ref_position, .keep_all = TRUE)

# Single proportion bar
ggplot(three_plexin_merge_shared, aes(x = "", fill = shared)) +
  geom_bar(position = "fill", width = 0.6) +
  scale_y_continuous(labels = scales::percent) +
  labs(
    x = NULL,
    y = "Percentage"
  ) +
  theme_minimal() +
  theme(
    legend.title = element_blank(),
    text = element_text(size = 14)
  )



plexin_sites_counts<- ggplot(
  three_plexin_merge_shared %>%
    mutate(
      conserved = ifelse(
        conserved,
        "Within plexin domain",
        "Outside plexin domain"
      )
    ),
  aes(x = conserved, fill = shared)
) +
  geom_bar(width = 0.6) +
  labs(
    x = NULL,
    y = "Count"
  ) +
  theme_minimal() +
  theme(
    legend.title = element_blank(),
    text = element_text(size = 20)
  )


ggsave("plexin_sites_counts.png",
       plexin_sites_counts,
       width = 8, height = 8, dpi = 300)


# Plots to show:
 # A) % of shared sites under positive selection (out of all sites under positive selection) 
 # B) % of sites under positive selection that overlap with the plexin like domains (out of all sites under positive selection) - 11.3% (5/44)
    # Say in text that none of these are shared by multiple homology groups
    # But that is not to say they are not important - some of these sites are very close to the CxWC motif#
 # C) Alignment of the conserved sites - mark sites under positive selection
 # D) Alignment of the sites under positive selection in more than 1 group (they are not in conserved regions to the plexin domains, so just show the schisto genes)








aln_for_plot <- readAAStringSet("ALIGNMENT_sequences_from_supp_file_7_subtelomeric_but_our_plexins.fa")   # or readDNAStringSet()

aln_sub <- aln_for_plot[grepl("178648_sspi.7960_sm.8344|74613_sbov.1354_Smp_349740|175768_sspi.5080_sm.9848|CAEEL", names(aln_for_plot))]

# Compute pairwise distances
d <- pwalign::stringDist(aln_sub, method = "hamming")

# Hierarchical clustering
hc <- hclust(as.dist(d))

# Reorder alignment by similarity
aln_ord <- aln_sub[hc$order]

# Plot
ggmsa(
  aln_ord,
  start = 250,
  end = 280,
  seq_name = TRUE
)


aln_for_plot <- readAAStringSet("ALIGNMENT_sequences_from_supp_file_7_subtelomeric_but_our_plexins.fa")   # or readDNAStringSet()

aln_sub <- aln_for_plot[grepl("178648_sspi.7960_sm.8344|74613_sbov.1354_Smp_349740|175768_sspi.5080_sm.9848", names(aln_for_plot))]

# Compute pairwise distances
d <- pwalign::stringDist(aln_sub, method = "hamming")

# Hierarchical clustering
hc <- hclust(as.dist(d))


# Reorder alignment by similarity
aln_ord <- aln_sub[hc$order]


# Plot
ggmsa(
  aln_ord,
  start = 75,
  end = 140,
  seq_name = TRUE
)

ggmsa(
  aln_ord,
  start = 141,
  end = 205,
  seq_name = TRUE
)





































