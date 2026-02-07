# read normalized data from Nanostring
# return 
# endo_expr - data frame of expression of endogenous genes
# hk_expr - data frame of house keep genes
read_norm_nstring <- function(fname) {
    assertthat::assert_that(file.exists(fname), msg=paste("input file missing:",fname))
    input_d <- read.csv(fname, check.names = FALSE)

    assertthat::assert_that("Sample ID" %in% input_d[,1],msg="missing 'Sample ID'")
    assertthat::assert_that("Endogenous" %in% input_d[,1],msg="missing 'Endogenous'")
    assertthat::assert_that("Housekeeping" %in% input_d[,1], msg='missing Housekeeping')

    row_indexes <- which(input_d[,1] %in% c("Sample ID","Endogenous","Housekeeping"))
    col_indexes <- which(!input_d[input_d[,1]=="Sample ID",] %in% c("Sample ID",""))
    assertthat::assert_that(length(col_indexes)>0,msg="cannot find any sample data in input file.")

    sample_ids <- as.character(names(input_d)[col_indexes])
    endo_gene_names <- input_d[input_d[,1]=="Endogenous",2]
    hk_gene_names <- input_d[input_d[,1]=="Housekeeping",2]

    endo_expr <- data.frame(t(input_d[input_d[,1]=="Endogenous",col_indexes]))
    rownames(endo_expr) <- sample_ids
    colnames(endo_expr) <- endo_gene_names

    hk_expr <- data.frame(t(input_d[input_d[,1]=="Housekeeping",col_indexes]))
    rownames(hk_expr) <- sample_ids
    colnames(hk_expr) <- hk_gene_names

    return(list(
        "endo_expr"=endo_expr,
        "hk_expr"=hk_expr
    ))
}

# calculate probe ratio
# for non-exon genes only
# return 
# endo_ratio - data frame of probe ratio
# sample_median - name array of sample median
# hk_ratio - data frame of housekeeper ratio
cal_probe_ratio <- function(endo_expr,hk_expr,probe_median) {
    assertthat::assert_that("Median" %in% colnames(probe_median),msg="'Median' not one of the column in probe median file")

    # note: probe ratio is NOT calculate for all the _3P/_5P probes
    exclude_probe <- unique(c(
        grep("_3P[0-9]\\b",colnames(endo_expr)),
        grep("_5P[0-9]\\b",colnames(endo_expr)),
        grep("_3P-[0-9]\\b",colnames(endo_expr)),
        grep("_5P-[0-9]\\b",colnames(endo_expr))
    ))

    assertthat::assert_that(
        sum(colnames(endo_expr) %in% probe_median[,1])==ncol(endo_expr),
        msg=paste0(
            "the following genes are NOT present in probe median file: ",
            paste(setdiff(colnames(endo_expr),probe_median[,1]),collapse=",")
        )
    )

    endo_probe_median <- probe_median[match(colnames(endo_expr),probe_median[,1]),"Median"]
    endo_probe_ratio <- sweep(endo_expr %>% mutate(
        across(everything(), as.numeric),
    ),2,endo_probe_median,"/") %>% select(-all_of(exclude_probe))

    sample_median <- apply(endo_probe_ratio,1,median)

    hk_probe_median <- probe_median[match(colnames(hk_expr),probe_median[,1]),"Median"]
    hk_probe_ratio <- sweep(
        x = hk_expr %>% mutate(
                across(everything(), as.numeric),
            ),
        MARGIN=2,
        STATS=hk_probe_median,
        FUN="/")
    
    return(list(
        "endo_probe_ratio"=endo_probe_ratio,
        "sample_median"=sample_median,
        "hk_probe_ratio"=hk_probe_ratio
    ))
}

# calculate sample ratio
# - sample ratio = probe_ratio / sample median
cal_sample_ratio <- function(endo_probe_ratio,sample_median) {
    assertthat::assert_that(sum(rownames(endo_probe_ratio) %in% names(sample_median))==nrow(endo_probe_ratio))
    sample_median <- sample_median[rownames(endo_probe_ratio)]
    sample_ratio <- sweep(
        x=endo_probe_ratio,
        MARGIN=1,
        STATS=sample_median,
        FUN="/")
    return(list("sample_ratio"=sample_ratio))
}

# calculate exon imbalance
cal_exon_imbalance <- function(endo_expr) {
    # need to figure out the genes that needs to be calculated
    gene_names <- unique(sapply(colnames(endo_expr)[unique(c(
        grep("_3P[0-9]\\b",colnames(endo_expr)),
        grep("_3P-[0-9]\\b",colnames(endo_expr))
    ))],function(x){strsplit(x,"_")[[1]][1]}))

    a <- sapply(gene_names,function(x){
        return(
            apply(endo_expr %>% select(grep(paste0(x,"_5"),colnames(endo_expr))),1,function(y){mean(as.numeric(y))}) /
            apply(endo_expr %>% select(grep(paste0(x,"_3"),colnames(endo_expr))),1,function(y){mean(as.numeric(y))})
        )
    })

}

# calculate gene expression
# there seems to be a constant on excel that don't know where it comes from
cal_gene_expr <- function(){

}

# unit test
library(dplyr)
fname <- "C:\\Users\\samle\\Documents\\workspace\\salivary-analyzer\\test files\\salivary analysis template 2025.csv"
probe_median_fname <- "C:\\Users\\samle\\Documents\\workspace\\salivary-analyzer\\test files\\Probe Medians_H&N.xlsx"

a <- read_norm_nstring(fname)
probe_median <- openxlsx::read.xlsx(probe_median_fname)
b <- cal_probe_ratio(a$endo_expr,a$hk_expr,probe_median)
b2 <- cal_sample_ratio(b$endo_probe_ratio,b$sample_median)
