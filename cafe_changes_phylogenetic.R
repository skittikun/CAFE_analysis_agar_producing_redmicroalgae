library(ggVennDiagram)
library(SuperExactTest)
library(ggvenn)
library(TreeTools)
library(phytools)
library(phangorn)
library(ggplot2)
library(ggtree)
library(stringr)
library(progress)
library(rentrez)
library(openxlsx)
library(ape)
library(dplyr)
library(glue)

setwd(".")
# Function to italicize only the genus and species in tip labels
italicize_genus_species <- function(tip_labels) {
    sapply(tip_labels, function(label) {
        # Split the label into parts
        parts <- strsplit(label, " ")[[1]]
        if (length(parts) >= 2) {
            genus <- parts[1]
            species <- parts[2]
            # Combine remaining parts for additional info
            additional_info <- if (length(parts) > 2) paste(parts[-c(1, 2)], collapse = " ") else ""
            # Use glue to format the label
            formatted_label <- glue("italic('{genus}')~italic('{species}')~'{additional_info}'")
        } else {
            # If there's no additional text, just return the label
            formatted_label <- label
        }
        return(formatted_label)
    })
}
orthofunc <- readRDS("orthogenefunction_go_19.rds")
namecon <- read.xlsx("convert_name.xlsx")
namecon$commonname <- italicize_genus_species(gsub("_", " ", namecon$species))

#update name of orthofunction
# Assuming namecon is your mapping data frame
  # Create a named vector for renaming from 'namecon' data frame
  rename_vector <- setNames(namecon$species, gsub("-", ".", namecon$ncbi))
  
  rename_vector <- rename_vector[!is.na(rename_vector)]
  
  # Function to replace substrings in column names
  replace_substring <- function(col_name, rename_vector) {
    for (ncbi_name in names(rename_vector)) {
      if (!is.na(ncbi_name) && grepl(ncbi_name, col_name)) {
        col_name <- gsub(ncbi_name, rename_vector[ncbi_name], col_name)
      }
    }
    return(col_name)
  }
  
  # Apply the function to all column names of orthofunc
  new_colnames <- sapply(colnames(orthofunc), replace_substring, rename_vector = rename_vector)
  
  # Update column names in orthofunc
  colnames(orthofunc) <- new_colnames
  
  
cafe_change <- read.csv("Gamma_change.tab", sep = "\t")
dim(cafe_change)
head(cafe_change)

clade_change <- read.csv("Gamma_clade_results.txt", sep = "\t")
clade_pval <- read.csv("Gamma_branch_probabilities.tab", sep = "\t")

#update column names
sp_name <- colnames(cafe_change)
sp_name <- sp_name[grepl("G|C", sp_name)]
#sp_name  <- gsub("\\.", "-", sp_name )
sp_name_clean <- gsub("_protein.*", "", sp_name) #gsub("\\.[1-9].$|\\.1[0-9].$", "", sp_name)
sum(sp_name_clean %in% namecon$ncbi)
setdiff(sp_name_clean, namecon$ncbi)

(sp_name_clean)
new_name <- namecon$species[match(sp_name_clean, namecon$ncbi)]

new_col <- c("FamilyID", paste0(new_name), paste0("internal_", 20:37))

#colnames(cafe_change) <- new_col

dim(cafe_change)

#Tree
        gm_tree <- read.tree("Gamma_asr.tre")
        sig_trees <- read.nexus("Significant_trees.tre")
        plot(sig_trees[[1]])
        nodelabels()
        
        maintree <- sig_trees[[1]]
        maintree$tip.label <- gsub(">_.*", ">", gsub("\\*", "", maintree$tip.label))
        gsub(".*_", "", gsub(".*protein", "", maintree$tip.label))
        gsub(">.*", "", gsub(".*<", "", maintree$tip.label))
        gsub("\\.", "", gsub(".*protein|X", "", colnames(cafe_change)))
        
        head(cafe_change)
        # Count Rows with Positive Values
        positive_counts <- colSums(cafe_change[, -1] > 0)
        
        # Count Rows with Negative Values
        negative_counts <- colSums(cafe_change[, -1] < 0)
        
        positive_counts
        negative_counts
        
        clade_change
        
        clade_change$inc <- paste0("+", clade_change$Increase)
        clade_change$de <- paste0("-", clade_change$Decrease)
        clade_change$tomatch <- gsub("_protein.*", "", clade_change$X.Taxon_ID)
        match(clade_change$tomatch, namecon$ncbi)
        
        #clade_change$commonname <- ifelse(is.na(match(clade_change$tomatch, namecon$ncbi)), clade_change$X.Taxon_ID, namecon$commonname[match(clade_change$tomatch, namecon$ncbi)])
        
        clade_change <- merge(clade_change, namecon, by.x = "tomatch", by.y = "ncbi", all.x = T, all.y= F)
        
        clade_change$tomatch2 <- clade_change$tomatch2
        clade_change[,1] <- clade_change$X.Taxon_ID
        
        clade_change$commonname[match(maintree$tip.label, clade_change$X.Taxon_ID)]
        clade_change$type <- factor(clade_change$type, levels = c(NA, "Glaucophyte",  "green", "brown", "diatom", "red"))
        
        clade_change$twocat <- paste(clade_change$type, clade_change$micro_macro, sep = "_")
        clade_change$twocat[grepl("NA_NA", clade_change$twocat)] <- NA
        clade_change$twocat <- factor(clade_change$twocat, levels = c(NA, "Glaucophyte_Glaucophyte", 
                                                                      "green_micro", "brown_macro", "diatom_diatom", 
                                                                      "red_micro", "red_macro"))
        unique(clade_change$Sulfated_polysaccharide)
        clade_change$Sulfated_polysaccharide <- factor(clade_change$Sulfated_polysaccharide, levels = c("agar",
                                                                                                        "carrageenan",
                                                                                                        "exopolysaccharide",
                                                                                                        "fucoidan",
                                                                                                        "homofucan", 
                                                                                                        "porphyran" ,
                                                                                                        "none",
                                                                                                        NA))
        #maintree$tip.label <- clade_change$commonname[match(maintree$tip.label, clade_change$X.Taxon_ID)]
        #unname(maintree$tip.label)
        #clade_change$node<- gsub(">.*", "", gsub(".*<", "", clade_change$X.Taxon_ID))
        #clade_change <- clade_change[match(maintree$edge[,2], clade_change$node_num),]
        # Plot the tree using ggtree
        ggtree(maintree) +
            geom_tiplab() +  # Add tip labels
            geom_text2(aes(label = node), hjust = -0.3, color = "darkblue") +  # Add node labels
            theme_tree() 
        # Join clade_change data with the tree using %<+%
        p <- ggtree(maintree, branch.length = 'rate') 
        
        p$data$label <- gsub(">.*", ">", p$data$label) 
        clade_change$tomatch
        sum(clade_change$tomatch %in% p$data$label)
        #maintree$edge <- clade_change[match(maintree$edge[,2], clade_change$node_num),]
        # Plot the tree with Increase labels
        p <- p %<+% clade_change
        p$data$toplotnode <- paste("<", p$data$node, ">", sep = "")
        p$data$label <- clade_change$commonname[match(p$data$label, clade_change$X.Taxon_ID)]
        # Plot the tree with Increase labels
        p + 
            geom_tiplab(parse = TRUE) +  # Add tip labels
            geom_text2(aes(x=branch, label = inc), hjust = 0.5, color = "darkblue", vjust = -0.8) +  # Use Increase for node labels
            geom_text2(aes(x=branch, label = de), hjust = 0.5, color = "red", vjust = 1.1) +  # Use Increase for node labels
            theme_tree2() +
            geom_treescale(x=0, y=0, width=0.1) +
            xlim(c(0, 2)) + xlab("Substitution per site") +
            theme(legend.position = c(0.9, 0.9))
        
        type_colors <- c("green" = "#66c2a5", "brown" = "brown", "diatom" = "#8da0cb", "red" = "#e78ac3", "Glaucophyte" = "#fc8d62")
        p + 
            geom_tree(aes(color = type)) +  # Color branches based on 'type'
            geom_tiplab(aes(color = type), parse = TRUE) +  # Color tip labels based on 'type'
            geom_text2(aes(x = branch, label = inc), hjust = 0.5, color = "darkblue", vjust = -0.8) +  # Additional node labels
            geom_text2(aes(x = branch, label = de), hjust = 0.5, color = "red", vjust = 1.1) +  # Additional node labels
            theme_tree2() +
            geom_treescale(x = 0, y = 0, width = 0.1) +
            xlim(c(0, 2)) + xlab("Substitution per site") +
            theme(legend.position = c(0.9, 0.9)) +
            scale_color_manual(values = type_colors ) 
        
        twocat_colors <- c("green_micro" = "#66c2a5", "brown_macro" = "brown", "diatom_diatom" = "#8da0cb", "red_micro" = "#e78ac3",
                           "red_macro" = "red",
                           "Glaucophyte_Glaucophyte" = "#fc8d62")
        twocat_labels <- c(
            "green_micro" = "green",
            "brown_macro" = "brown",
            "diatom_diatom" = "diatom",
            "red_micro" = "micro red",
            "red_macro" = "macro red",
            "Glaucophyte_Glaucophyte" = "Glaucophyte"
        )
        # Plot the tree with custom colors and legend labels
        p + 
            geom_tree(aes(color = twocat)) +  # Color branches based on 'twocat'
            geom_tiplab(aes(color = twocat, x = 1.1), parse = TRUE) +  # Color tip labels based on 'twocat'
            geom_text2(aes(x = branch, label = inc), hjust = 0.5, color = "darkblue", vjust = -0.8) +  # Additional node labels
            geom_text2(aes(x = branch, label = de), hjust = 0.5, color = "red", vjust = 1.1) +  # Additional node labels
            theme_tree2() +
            geom_treescale(x = 0, y = 0, width = 0.1) +
            xlim(c(0, 2)) + xlab("Substitution per site") +
            theme(legend.position = c(0.9, 0.5)) +
            scale_color_manual(values = twocat_colors, labels = twocat_labels ) +
            geom_tippoint(aes(shape=Sulfated_polysaccharide, color = twocat, x = 1.05), size=3, alpha=.75) +
            labs(color="Types", shape="Sulfated Polysaccharide") +
            guides(color = guide_legend(override.aes = list(label = "")))
        
        #highlight nodes of interest
        p + 
            geom_tree(aes(color = twocat)) +  # Color branches based on 'twocat'
            geom_tiplab(aes(color = twocat, x = 1.1), parse = TRUE) +  # Color tip labels based on 'twocat'
            geom_text2(aes(x = branch, label = inc), hjust = 0.5, color = "darkblue", vjust = -0.8) +  # Additional node labels
            geom_text2(aes(x = branch, label = de), hjust = 0.5, color = "red", vjust = 1.1) +  # Additional node labels
            theme_tree2() +
            geom_treescale(x = 0, y = 0, width = 0.1) +
            xlim(c(0, 2)) + xlab("Substitution per site") +
            theme(legend.position = c(0.9, 0.5)) +
            scale_color_manual(values = twocat_colors, labels = twocat_labels) +
            geom_tippoint(aes(shape=Sulfated_polysaccharide, color = twocat, x = 1.05), size=3, alpha=.75) +
            labs(color="Types", shape="Sulfated Polysaccharide") +
            guides(color = guide_legend(override.aes = list(label = ""))) +
            # Highlight nodes
            geom_hilight(node=33, fill="yellow", alpha=0.3) +
            geom_hilight(node=37, fill="green", alpha=0.3) +
            geom_hilight(node=30, fill="green", alpha=0.3) +
            geom_hilight(node=35, fill="pink", alpha=0.3)
        
        # Plot the tree with custom colors, legend labels, and node numbers
        p + 
            geom_tree(aes(color = twocat)) +  # Color branches based on 'twocat'
            geom_tiplab(aes(color = twocat, x = 1.1), parse = TRUE) +  # Color tip labels based on 'twocat'
            geom_text2(aes(x = branch, label = inc), hjust = 0.5, color = "darkblue", vjust = -0.8) +  # Additional node labels
            geom_text2(aes(x = branch, label = de), hjust = 0.5, color = "red", vjust = 1.1) +  # Additional node labels
            geom_text2(aes(label = toplotnode), hjust = -0.3,color = "black") +  # Add node numbers
            theme_tree2() +
            geom_treescale(x = 0, y = 0, width = 0.1) +
            xlim(c(0, 2)) + xlab("Substitution per site") +
            theme(legend.position = c(0.9, 0.5)) +
            scale_color_manual(values = twocat_colors, labels = twocat_labels) +
            geom_tippoint(aes(shape=Sulfated_polysaccharide, color=twocat, x=1.09), size=3, alpha=.75) +
            labs(color="Types", shape="Sulfated Polysaccharide") +
            guides(color = guide_legend(override.aes = list(label = "")))
        
        
        
        #collapse nodes
        #node 33 are all agar produced macro red algae
        #node 32 and 31 are non-agar macro red algae
        #node 29 and 28 are non-agar micro red algae
        p2 <- p + 
            geom_tree(aes(color = twocat)) +  # Color branches based on 'twocat'
            geom_tiplab(aes(color = twocat, x = 1.1), parse = TRUE) +  # Color tip labels based on 'twocat'
            geom_text2(aes(x = branch, label = inc), hjust = 0.5, color = "darkblue", vjust = -0.8) +  # Additional node labels
            geom_text2(aes(x = branch, label = de), hjust = 0.5, color = "red", vjust = 1.1) +  # Additional node labels
            geom_text2(aes(label = node), hjust = -0.3, vjust = -0.3, color = "black") +  # Add node numbers
            theme_tree2() +
            geom_treescale(x = 0, y = 0, width = 0.1) +
            xlim(c(0, 2)) + xlab("Substitution per site") +
            theme(legend.position = c(0.9, 0.5)) +
            scale_color_manual(values = twocat_colors, labels = twocat_labels) +
            geom_tippoint(aes(shape=Sulfated_polysaccharide, color=twocat, x=1.05), size=3, alpha=.75) +
            labs(color="Types", shape="Sulfated Polysaccharide") +
            guides(color = guide_legend(override.aes = list(label = "")))
        
        # List of nodes to collapse
        # Collapse clades
        p_collapsed <- p2 %>%
            collapse(node=33, mode='min', fill="red") %>%
            collapse(node=37, mode='min', fill="pink") +
            geom_cladelabel(node=33, label="agar macro red algae", align=TRUE, offset.text=0.0, color="red") +
            geom_cladelabel(node=37, label="non-agar micro red algae", align=TRUE, offset.text=0.0, color="pink")
        print(p_collapsed)

#branch
    #1) branch 11, 12, 13
    #2) branch 10, 15, 14, 16
    #3) branch 9, 8, 18, 17
        p_branch <- read.csv("Gamma_branch_probabilities.tab", sep = "\t")
        cafe_change
        p_branch[2,3]
        cafe_change[2,3]
        head(cafe_change)
        # Define groups based on branches to collapse
        groups <- list(
            c(11, 12, 13, 33, 34),  # Group 1 agar macro red
            c(10, 14, 15, 16, 36, 35),  # Group 2 non-agar macro red
            c(9, 8, 30),   # Group 3 non-agar micro red
            c(9, 8, 18, 17, 30, 37, -29) #Group 4 non-agar micro red upper
        )
        names(groups) <- c("agar_macro_red", "nonagar_macro_red", "nonagar_micro_red", "nonagar_micro_red_upper")
        
        summary_group <- list()
        collaspe_group <- list()
        gain_list <- list()
        neut_list <- list()
        loss_list <- list()
        for(i in 1:length(groups)){
            #i = 1
            groups[[i]]
            sub_dt <- cafe_change[, grepl(paste(paste0("\\.", abs(groups[[i]]), ".$"), sep = "", collapse = "|"), colnames(cafe_change))]
            head(sub_dt)
            sub_dt[grep("OG0000704", cafe_change$FamilyID),]
            #subtracted by upper
            sub_dt[, grepl(paste(paste0("\\.", abs(groups[[i]][groups[[i]]<0]), ".$"), sep = "", collapse = "|"), colnames(sub_dt))] <- -1*sub_dt[, grepl(paste(paste0("\\.", abs(groups[[i]][groups[[i]]<0]), ".$"), sep = "", collapse = "|"), colnames(sub_dt))]
            sub_dt$netgl <- rowSums(sub_dt)
            #rowSums(sub_dt[, grepl(paste(paste0("\\.", abs(groups[[i]]), ".$"), sep = "", collapse = "|"), colnames(sub_dt))])
            sub_dt <- cbind("FamilyID" = cafe_change[,1], sub_dt)
            #add functions later
            
            sum_sub <- sub_dt %>% dplyr::summarise(gain = sum(netgl > 0, na.rm = T),
                                        neutral = sum(netgl == 0, na.rm = T),
                                        loss = sum(netgl < 0, na.rm = T))
            collaspe_group[[i]] <- sub_dt
            summary_group[[i]] <- sum_sub
            
            gain_list[[i]]  <- list(sub_dt[sub_dt$netgl > 0,])
            neut_list[[i]]  <- list(sub_dt[sub_dt$netgl == 0,])
            loss_list[[i]]  <- list(sub_dt[sub_dt$netgl < 0,])
            
    
            
        }
        names(collaspe_group) <- names(groups)
        names(summary_group) <- names(groups)
        names(gain_list) <- names(groups)
        names(neut_list) <- names(groups)
        names(loss_list) <- names(groups)
        
        lapply(collaspe_group, ncol)
        summary_group
        
        #venn and superexact
            gain_list_venn <- lapply(gain_list, function(sublist) {
                sublist[[1]]$FamilyID
            })
            neut_list_venn <- lapply(neut_list, function(sublist) {
                sublist[[1]]$FamilyID
            })
            loss_list_venn <- lapply(loss_list, function(sublist) {
                sublist[[1]]$FamilyID
            })
            titleIN <- "Expansion"
            ggvenn(
                gain_list_venn[c(1, 2, 4)], 
                fill_color = c("gold", "pink", "#E2F0CB"),#c("#FF9AA2", "#FFDAC1", "#E2F0CB", "#C7CEEA", "#B5EAD7"),
                stroke_size = 0.5, set_name_size = 4
            ) + ggtitle(titleIN) +
                theme(plot.title = element_text(hjust = 0.5))
            
            ggsave(paste0("plots/venn", titleIN, ".png"),
                   width = 12, height = 8, dpi = 300)
            
            tocheck <- c(gain_list_venn[c(1,  4)], loss_list_venn[c(1,  4)])
            names(tocheck) <- paste(c("gain", "gain", "loss", "loss"), names(tocheck), sep = "_")
            titleIN <- "Check"
            ggvenn(
                tocheck, 
                fill_color = c("#FF9AA2", "#FFDAC1", "#E2F0CB", "#C7CEEA", "#B5EAD7"),
                stroke_size = 0.5, set_name_size = 4
            ) + ggtitle(titleIN) +
                theme(plot.title = element_text(hjust = 0.5))
            
            todetermine <- c(gain_list_venn[c(1)], loss_list_venn[c(1)], loss_list_venn[c(2, 4)])
            names(todetermine) <- paste(c("gain", "loss", "loss", "loss"), names(todetermine), sep = "_")
            titleIN <- "Expansion"
            ggvenn(
                todetermine, 
                fill_color = c("#FF9AA2", "#FFDAC1", "#E2F0CB", "#C7CEEA", "#B5EAD7"),
                stroke_size = 0.5, set_name_size = 3
            ) + ggtitle(titleIN) +
                theme(plot.title = element_text(hjust = 0.5))
            
            todetermine2 <- c(gain_list_venn[c(1)], loss_list_venn[c(1)], gain_list_venn[c(2, 4)])
            names(todetermine2) <- paste(c("gain", "loss", "gain", "gain"), names(todetermine2), sep = "_")
            titleIN <- "Contraction"
            ggvenn(
                todetermine2, 
                fill_color = c("#FF9AA2", "#FFDAC1", "#E2F0CB", "#C7CEEA", "#B5EAD7"),
                stroke_size = 0.5, set_name_size = 3
            ) + ggtitle(titleIN) +
                theme(plot.title = element_text(hjust = 0.5))
            
            todetermine3 <- list(
                              "gain_agar_macro_red" = gain_list_venn[[c(1)]], 
                              "loss_agar_macro_red" = loss_list_venn[[c(1)]], 
                              "nochange_loss_nonagar_macro_red" = union(loss_list_venn[[c(2)]], neut_list_venn[[c(2)]]), 
                              "nochange_loss_nonagar_micro_red" = union(loss_list_venn[[c(4)]], neut_list_venn[[c(4)]]))
            
            titleIN <- "Expansion vs Nochange_Contract"
            ggvenn(
              todetermine3, 
              fill_color = c("#FF9AA2", "#FFDAC1", "#E2F0CB", "#C7CEEA", "#B5EAD7"),
              stroke_size = 0.5, set_name_size = 3
            ) + ggtitle(titleIN) +
              theme(plot.title = element_text(hjust = 0.5))
            
            todetermine4 <- list(
              "gain_agar_macro_red" = gain_list_venn[[c(1)]], 
              "loss_agar_macro_red" = loss_list_venn[[c(1)]], 
              "nochange_gain_nonagar_macro_red" = union(gain_list_venn[[c(2)]], neut_list_venn[[c(2)]]), 
              "nochange_gain_nonagar_micro_red" = union(gain_list_venn[[c(4)]], neut_list_venn[[c(4)]]))
            
            titleIN <- "Contraction vs Nochange_Expand"
            ggvenn(
              todetermine4, 
              fill_color = c("#FF9AA2", "#FFDAC1", "#E2F0CB", "#C7CEEA", "#B5EAD7"),
              stroke_size = 0.5, set_name_size = 3
            ) + ggtitle(titleIN) +
              theme(plot.title = element_text(hjust = 0.5))
            
            
        mall <- max(unlist(lapply(c(gain_list_venn, neut_list_venn, loss_list_venn), length)))
        
        tosuper <- c(gain_list_venn[c(1, 2,  4)], loss_list_venn[c(1, 2,  4)])
        names(tosuper) <- c("g_agar_mac_g", "g_nonagar_mac_g", "g_nonagar_mic_g",
                            "l_agar_mac_l", "l_nonagar_mac_l", "l_nonagar_mic_l")
        n=mall
        r_strings <- do.call(paste0, replicate(5, sample(LETTERS, n, TRUE), FALSE))
        input=tocheck #lapply(c(40,60,80,200),function(x,s) sample(s,x),s=r_strings)
        Result=supertest(tosuper,n=n)
        #plot the intersections with a split y-axis
        #show elements of the intersections with no more than 20 elements
        #png('examples/ex1.png',width=2000,height=2000,res=300)
        plot(Result, 
             Layout = "landscape", 
             sort.by = "size", 
             keep = FALSE,
             bar.split = c(70, 180), 
             show.elements = TRUE, 
             elements.cex = 0.2,  # Reduce element text size
             elements.list = subset(summary(Result)$Table, Observed.Overlap <= 20),
             show.expected.overlap = TRUE, 
             expected.overlap.style = "hatchedBox",
             color.expected.overlap = 'red',
             cex.axis = 0.7,      # Reduce axis text size
             cex.lab = 0.7,       # Reduce axis label size
             cex.main = 0.8)      # Reduce main title size
        #dev.off()
        
        tosuper_neutral <- c(gain_list_venn[c(1, 2,  4)], 
                             list("l_agar_mac_l"=union(loss_list_venn[[1]], neut_list_venn[[1]])),
                             list("l_nonagar_mac_l"=union(loss_list_venn[[2]], neut_list_venn[[2]])),
                                  list("l_nonagar_mic_l"=union(loss_list_venn[[4]], neut_list_venn[[4]])))
                             #loss_list_venn[c(1, 2,  4)], neut_list_venn[c(1,2, 4)])
        names(tosuper_neutral) <- c("g_agar_mac_g", "g_nonagar_mac_g", "g_nonagar_mic_g",
                            "l_agar_mac_l", "l_nonagar_mac_l", "l_nonagar_mic_l")
        mall <- max(unlist(lapply(c(gain_list_venn, neut_list_venn, loss_list_venn, tosuper_neutral), length)))
        n=mall
        r_strings <- do.call(paste0, replicate(5, sample(LETTERS, n, TRUE), FALSE))
        input=tocheck #lapply(c(40,60,80,200),function(x,s) sample(s,x),s=r_strings)
        Result_neutral=supertest(tosuper_neutral,n=n)
        #plot the intersections with a split y-axis
        #show elements of the intersections with no more than 20 elements
    plot(Result_neutral, 
         Layout = "landscape", 
         sort.by = "size", 
         keep = FALSE,
         bar.split = c(70, 180), 
         show.elements = TRUE, 
         elements.cex = 0.2,  # Reduce element text size
         elements.list = subset(summary(Result)$Table, Observed.Overlap <= 20),
         show.expected.overlap = TRUE, 
         expected.overlap.style = "hatchedBox",
         color.expected.overlap = 'red',
         cex.axis = 0.7,      # Reduce axis text size
         cex.lab = 0.7,       # Reduce axis label size
         cex.main = 0.8)      # Reduce main title size
   
    #check the gene family of interest
    #1. expand in agar producing macro red algae but contracted in non-agar macro algae and non-agar micro algae
    names(gain_list_venn)
    gain_macro_intersect <- intersect(gain_list_venn[[1]], intersect(loss_list_venn[[2]], loss_list_venn[[4]]))
    gain_macro_intersect_dt <- orthofunc[orthofunc$Orthogroup %in% gain_macro_intersect, ]
    #head(gain_macro_intersect_dt)
    
    #2. contracted in agar producing macro red algae but expand in non-agar macro algae and non-agar micro algae
    names(loss_list_venn)
    loss_macro_intersect <- intersect(loss_list_venn[[1]], intersect(gain_list_venn[[2]], gain_list_venn[[4]]))
    loss_macro_intersect_dt <- orthofunc[orthofunc$Orthogroup %in% loss_macro_intersect, ]
    #head(loss_macro_intersect_dt)
    
    toexcel <- list("gain" = gain_macro_intersect_dt,
                    "loss" = loss_macro_intersect_dt)
    #write.xlsx(toexcel, "expand_contract_agarredmacro.xlsx")
    #3. expanded in agar producing macro red algae but contracted or no change in non-agar macro algae and non-agar micro algae
    names(gain_list_venn)
    names(todetermine3)
    gain_macro_intersect_neutral <- intersect(todetermine3[[1]], 
                                              intersect(todetermine3[[3]], todetermine3[[4]]))
    gain_macro_intersect_dt_neutral <- orthofunc[orthofunc$Orthogroup %in% gain_macro_intersect_neutral, ]
    #head(gain_macro_intersect_dt)
    
    #4. contracted in agar producing macro red algae but expanded or no change in non-agar macro algae and non-agar micro algae
    names(loss_list_venn)
    names(todetermine4)
    loss_macro_intersect_neutral <- intersect(todetermine4[[2]], 
                                              intersect(todetermine4[[3]], todetermine4[[4]]))
    loss_macro_intersect_dt_neutral  <- orthofunc[orthofunc$Orthogroup %in% loss_macro_intersect_neutral, ]
    #head(loss_macro_intersect_dt)
    
    toexcel_neutral <- list("gain" = gain_macro_intersect_dt_neutral,
                    "loss" = loss_macro_intersect_dt_neutral)
    #write.xlsx(toexcel_neutral, "expand_contract_agarredmacro_neutral.xlsx")
    head(toexcel)
        #1. expand in agar producing macro red algae but contracted in non-agar macro algae and non-agar micro algae
        names(gain_list_venn)
        gain_macro <- gain_list_venn[[1]]#intersect(gain_list_venn[[1]], intersect(loss_list_venn[[2]], loss_list_venn[[4]]))
        gain_macro_dt <- orthofunc[orthofunc$Orthogroup %in% gain_macro, ]
        #head(gain_macro_intersect_dt)
        
        #2. contracted in agar producing macro red algae but expand in non-agar macro algae and non-agar micro algae
        names(loss_list_venn)
        loss_macro<- loss_list_venn[[1]]#intersect(loss_list_venn[[1]], intersect(gain_list_venn[[2]], gain_list_venn[[4]]))
        loss_macro_dt <- orthofunc[orthofunc$Orthogroup %in% loss_macro, ]
        #head(loss_macro_intersect_dt)
        
        toexcel_gl <- list("gain" = gain_macro_dt,
                        "loss" = loss_macro_dt)
        #write.xlsx(toexcel_gl, "expand_contract_agarredmacro_gl.xlsx")
        head(toexcel_gl)
    
    #compare to BLAST results
      blast_res <- read.xlsx("polysaccharide_ortho_group.xlsx")
        #update colnames
        colnames(blast_res)
        new_colnames_blast <- sapply(colnames(blast_res), replace_substring, rename_vector = rename_vector)
        colnames(blast_res) <- new_colnames_blast
        head(blast_res)
        

        
        intersect(blast_res$Orthogroup, gain_macro_intersect_dt$Orthogroup)
        intersect(blast_res$Orthogroup, loss_macro_intersect_dt$Orthogroup)
        
        blast_res[blast_res$Orthogroup %in% gain_macro_intersect_dt$Orthogroup,]
        blast_res[blast_res$Orthogroup %in% loss_macro_intersect_dt$Orthogroup,]
    
      #find which subset contains SULT
        sult_oi <- blast_res$Orthogroup[grepl("SULT", blast_res$gene_of_interest)]
        gain_list_venn
        names(gain_list_venn)
        lapply(gain_list_venn, function(x){sum(grepl((sult_oi), x))})
        lapply(loss_list_venn, function(x){sum(grepl((sult_oi), x))}) #non of these clades contain SULT
        
        #check with cafe_change
        cafe_change_new <- cafe_change
        new_colnames_ccn <- sapply(colnames(cafe_change_new ), replace_substring, rename_vector = rename_vector)
        colnames(cafe_change_new) <- new_colnames_ccn
        cafe_change_new[cafe_change_new$FamilyID %in% sult_oi,]
        
        gain_macro_intersect_dt[gain_macro_intersect_dt$Orthogroup %in% "OG0000704",]
        names(gain_list)
        onlygain <- gain_list[[1]][[1]]
        onlygain[onlygain$FamilyID %in% "OG0000704",]
        onlygain[onlygain$FamilyID %in% "OG0000077",]
        cafe_change_new[cafe_change_new$FamilyID %in% "OG0000077",]
        
        
        onlyloss <- loss_list[[1]][[1]]
        
        intersect(onlygain$FamilyID, blast_res$Orthogroup)
        intersect(onlyloss$FamilyID, blast_res$Orthogroup)
        

        toexcel_glb <- lapply(toexcel_gl, function(X){merge(X, blast_res, by = "Orthogroup", all.x = T, all.y = F)})
        #write.xlsx(toexcel_glb, "expand_contract_agarredmacro_gl_blast.xlsx")
        
        toexcel_glb_neutral <- lapply(toexcel_neutral, function(X){merge(X, blast_res, by = "Orthogroup", all.x = T, all.y = F)})
        lapply(toexcel_glb_neutral, function(X){dim(X[!is.na(X$gene_of_interest),])})
        goi_toexcel_glb_neutral <- lapply(toexcel_glb_neutral, function(X){X[!is.na(X$gene_of_interest),]})
        
        length(unique(unlist(str_split(goi_toexcel_glb_neutral[[1]]$locus_of_interest, ", "))))
        length(unique(unlist(str_split(goi_toexcel_glb_neutral[[2]]$locus_of_interest, ", "))))
        #write.xlsx(toexcel_glb_neutral, "expand_contract_agarredmacro_gl_blast_neutral.xlsx")
        
        curated <- read.xlsx("togetgene_mod_dedup_added.xlsx")    
        #edit name of CESA UDP-galactose-4-epimerase to GALE
        curated[curated$definition %in% "UDP-galactose-4-epimerase",]$`gene.name` <- "GALE"
        sum_curated <- curated %>% group_by(gene.name, definition) %>% dplyr::summarise(count = n())
        dim(sum_curated)
        sum(duplicated(sum_curated$gene.name))
        
        dim(blast_res)
        table(blast_res$gene_of_interest)
        length(unique(blast_res$gene_of_interest))
        
        #update GALE on blast_res
        blast_res$gene_of_interest[grepl(paste(curated[curated$gene.name %in% "GALE",]$curated_name, collapse = "|"), blast_res$locus_of_interest)] <- "GALE"
        curated[curated$gene.name %in% "GALE",]$curated_name #use to check in excel
        
        missing_blast <- setdiff(sum_curated$gene.name, blast_res$gene_of_interest)
        missing_blast_dt <- curated[(curated$gene.name %in% missing_blast), c("gene.name", "definition")]
        missing_blast_dt <- missing_blast_dt[!duplicated(missing_blast_dt$gene.name),]
        
        goi_toexcel_glb <- lapply(toexcel_glb, function(X){X[!is.na(X$gene_of_interest),]})
        #toexcel_glb
        gain_blast_dt_only <- curated[grepl(paste(c(goi_toexcel_glb[[1]]$gene_of_interest, "GALE"), collapse = "|"), curated$gene.name), c("gene.name", "definition")]
        gain_blast_dt_only <- gain_blast_dt_only[!duplicated(gain_blast_dt_only$gene.name),]
        
        loss_blast_dt_only <- curated[grepl(paste(c(goi_toexcel_glb[[2]]$gene_of_interest, "GALE"), collapse = "|"), curated$gene.name), c("gene.name", "definition")]
        loss_blast_dt_only <- loss_blast_dt_only[!duplicated(loss_blast_dt_only$gene.name),]
        
        write.xlsx(list("gain" = gain_blast_dt_only,
                        "loss" = loss_blast_dt_only), "curated_gain_loss_only.xlsx")
        
        
        
        
        gain_blast_dt <- curated[grepl(paste(c(goi_toexcel_glb_neutral[[1]]$gene_of_interest, "GALE"), collapse = "|"), curated$gene.name), c("gene.name", "definition")]
        gain_blast_dt <- gain_blast_dt[!duplicated(gain_blast_dt$gene.name),]
        
        loss_blast_dt <- curated[grepl(paste(c(goi_toexcel_glb_neutral[[2]]$gene_of_interest, "GALE"), collapse = "|"), curated$gene.name), c("gene.name", "definition")]
        loss_blast_dt <- loss_blast_dt[!duplicated(loss_blast_dt$gene.name),]
        curate_gain_lost_list <- list("gain" = gain_blast_dt,
                                                      "loss" = loss_blast_dt)
        #write.xlsx(curate_gain_lost_list, "genome/toblast/curated_gain_loss.xlsx")
        
        #write.xlsx(missing_blast_dt, "genome/toblast/curated_missing.xlsx")
        #write.xlsx(sum_curated, "genome/toblast/summary_curated.xlsx")
        
        
        
        #node with example expansion  
        onlygain[onlygain$FamilyID %in% "OG0000704",]
        onlygain[onlygain$FamilyID %in% "OG0000077",]
        cafe_change_new[cafe_change_new$FamilyID %in% "OG0000077",]
        
        orthogene <- read.csv("Orthogroups19/Orthogroups/Orthogroups.tsv", sep = "\t")
        colnames(orthogene)
        new_colnames_orthogene <- sapply(colnames(orthogene), replace_substring, rename_vector = rename_vector)
        colnames(orthogene) <- gsub("_protein", "", new_colnames_orthogene)
        
        
        family_oi <- c("OG0000077", "OG0000267", "OG0001141", "OG0000704")
        gene_oi <- c("GT", "GT", "PAPR2", "SULT")
        for(m in 1:length(family_oi)){
        #m = 4
            foi_input <- cafe_change_new[cafe_change_new$FamilyID %in% family_oi[m],]
            tfoi_input <- as.data.frame(t(foi_input[-1]))
            colnames(tfoi_input) <- family_oi[m]
            tfoi_input$tomatch <- gsub("_protein.*", "", row.names(tfoi_input))
            
            
            gene_oi_each <- gene_oi[m]
            
            #onlygain[onlygain$FamilyID %in% family_oi[m],]
            
            tfoi_input$tomatch <- gsub(">", "", gsub(".*<", "", gsub("X", "", gsub("<$", ">", gsub("\\.", "<", row.names(tfoi_input))))))
            
            clade_change$tomatch2 <- gsub(">", "", gsub(".*<", "", clade_change$X.Taxon_ID))
            clade_change_foi <- merge(clade_change, tfoi_input, by.x = "tomatch2", by.y = "tomatch")
            
            #add list of the genes in family group
            
            orthofunc_input <- orthogene[orthogene$Orthogroup %in% family_oi[m], ]#grepl("seqid", colnames(orthofunc))]
            torthofunc_input <- as.data.frame(t(orthofunc_input))
            colnames(torthofunc_input) <- "geneinfamily"
            torthofunc_input$geneinfamily[is.na(torthofunc_input$geneinfamily)] <- ""
            
            torthofunc_input$tomatch <- gsub("seqid ", "", row.names(torthofunc_input))
            
            clade_change_foi <- merge(clade_change_foi, torthofunc_input, by.x = "species", by.y = "tomatch", all.x = T, all.y= F)
            
            #keep order and tomatch to the front
            clade_change_foi <- clade_change_foi[order(match(clade_change_foi$tomatch2, clade_change$tomatch2)), ]
            clade_change_foi <- clade_change_foi[, c("tomatch", setdiff(names(clade_change_foi), "tomatch"))] #clade_change_foi %>% dplyr::select(tomatch, everything()) #keep the order
            
            
            p_foi <- ggtree(maintree, branch.length = 'rate') 
            
            p_foi$data$label <- gsub(">.*", ">", p_foi$data$label) 
            # Plot the tree with Increase labels
            p_foi <- p_foi %<+% clade_change_foi
            p_foi$data$toplotnode <- paste("<", p_foi$data$node, ">", sep = "")
            p_foi$data$label <- clade_change$commonname[match(p_foi$data$label, clade_change$X.Taxon_ID)]
            p_foi$data$tofamily <- data.frame(p_foi$data[family_oi[m]])[,1]
            p_foi$data$label_geneinfamily <- gsub("\\'\\'", "\\'", paste0(p_foi$data$label, ": ", p_foi$data$geneinfamily, "'")) #paste0(p_foi$data$label, " ", (p_foi$data$geneinfamily))
            # Plot the tree with Increase labels
            p_out <- p_foi + 
                geom_tree(aes(color = twocat)) +  # Color branches based on 'twocat'
                geom_tiplab(aes(label = label_geneinfamily, color = twocat, x = 1.1), parse = TRUE) +
                geom_text2(aes(x = branch, label = inc), hjust = 0.5, color = "darkblue", vjust = -0.8) +  # Additional node labels
                geom_text2(aes(x = branch, label = de), hjust = 0.5, color = "red", vjust = 1.1) +  # Additional node labels
                geom_text2(aes(label = tofamily), hjust = -0.4, color = "black") +  # Add node numbers
                theme_tree2() +
                geom_treescale(x = 0, y = 0, width = 0.1) +
                xlim(c(0, 3)) + xlab("Substitution per site") +
                scale_color_manual(values = twocat_colors, labels = twocat_labels) +
                geom_tippoint(aes(shape=Sulfated_polysaccharide, color=twocat, x=1.06), size=3, alpha=.75) +
                labs(color="Types", shape="Sulfated Polysaccharide") +
                guides(color = guide_legend(override.aes = list(label = ""))) +
                #theme(legend.position = "topleft") + #, plot.title = element_text(hjust = 0, vjust=1)) +
                ggtitle(paste0(gene_oi_each, ": " ,family_oi[m]))
            ggsave(plot = p_out, paste0("", gene_oi_each, "_", family_oi[m], ".png"), width = 15, height = 10, units = "in", dpi = 500)
            #ggsave(plot = p_out, file = paste0("", gene_oi_each, "_", family_oi[m], ".svg"), width = 4, height = 3, units = "in")
        }
        
 
