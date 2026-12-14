library(tidverse)
library(Biostrings)
library(openxlsx)

# --- NASTAVENÍ CEST (v rámci R projektu) ---
all_alleles_dir <- "ALL_alleles"
lib9_dir        <- "LIB_9"

# --- TVOJE FUNKCE ---
# Ujisti se, že je evaluate_alleles načtená (např. přes source("moje_funkce.R") nebo definovaná výše)

# --- POMOCNÁ FUNKCE PRO ČÍSELNÉ (PŘIROZENÉ) ŘAZENÍ LOKUSŮ ---
natural_order_vec <- function(x) {
  prefix <- sub("[0-9]+$", "", x)
  num    <- suppressWarnings(as.numeric(sub("^.*?([0-9]+)$", "\\1", x)))
  num[is.na(num)] <- Inf
  order(prefix, num, x)
}

# --- NALEZENÍ VŠECH SOUBORŮ V LIB_9 (VČETNĚ PODSLOŽEK) ---
lib9_files <- list.files(
  path = lib9_dir,
  pattern = "\\.fasta$",
  full.names = TRUE,
  recursive = TRUE
)

# --- PRŮCHOD SOUBORY A POROVNÁNÍ ---
results <- lapply(lib9_files, function(query_file) {
  file_name <- basename(query_file)
  
  # 1. ID vzorku, např. "112" ze "Sci_112_1_top6.fasta"
  sample_id <- sub("^Sci_([^_]+)_.*$", "\\1", file_name)
  
  # 2. Číslo (1 až 5), např. "1" ze "Sci_112_1_top6.fasta"
  replicate_num <- sub("^Sci_[^_]+_([^_]+)_.*$", "\\1", file_name)
  
  # 3. Písmeno složky, např. "A" ze složky "Sci_A"
  parent_folder <- basename(dirname(query_file))
  folder_letter <- sub("^Sci_", "", parent_folder)
  
  # Výsledný přehledný název / klíč, např. "Sci_112_A_1"
  eval_id <- paste("Sci", sample_id, folder_letter, replicate_num, sep = "_")
  
  # Cesta k referenčnímu souboru v ALL_alleles
  ref_file <- file.path(all_alleles_dir, paste0("Sci_", sample_id, "_ALL-alleles.fasta"))
  
  if (!file.exists(ref_file)) {
    warning(paste("Nenalezen referenční soubor pro:", file_name, "-> hledáno:", ref_file))
    return(NULL)
  }
  
  # Volání tvé funkce evaluate_alleles
  res <- evaluate_alleles(query_file, ref_file)
  
  list(
    eval_id       = eval_id,
    sample_id     = sample_id,
    folder_letter = folder_letter,
    replicate_num = replicate_num,
    query_file    = query_file,
    ref_file      = ref_file,
    result        = res
  )
})

results <- Filter(Negate(is.null), results)
names(results) <- vapply(results, `[[`, character(1), "eval_id")
print(results)

# --- 1. PŘEVOD `results` DO DLOUHÉ TABULKY + FILTR < 20 % Z MAXIMA VZORKU ---
long_df <- bind_rows(lapply(results, function(item) {
  sum_df <- item$result$summary
  
  df_one <- sum_df %>%
    filter(!Allele %in% c("Ambiguous", "No_match")) %>%
    mutate(Reads = as.numeric(Reads)) %>%
    filter(!is.na(Reads), Reads > 0)
  
  if (nrow(df_one) == 0) {
    return(NULL)
  }
  
  # Práh 20 % z nejvyšší hodnoty readů v daném vzorku (souboru)
  max_reads <- max(df_one$Reads, na.rm = TRUE)
  threshold <- 0.20 * max_reads
  
  df_one %>%
    filter(Reads >= threshold) %>%
    mutate(
      sample_id     = item$sample_id,
      folder_letter = item$folder_letter,
      replicate_num = item$replicate_num,
      sample_label  = paste0("Sci_", item$sample_id),
      col_id        = paste0(folder_letter, replicate_num),
      locus         = sub("_.*$", "", Allele)
    )
}))

# --- 2. POŘADÍ SLOUPCŮ (A1..A5, B1..B5, ..., H1..H5) ---
col_order <- as.vector(sapply(LETTERS[1:8], function(let) paste0(let, 1:5)))
extra_cols <- sort(setdiff(unique(long_df$col_id), col_order))
col_order  <- c(col_order, extra_cols)

# --- 3. SESTAVENÍ TABULKY (EXCELOVÝ VZOREC PŘI VÍCE HODNOTÁCH) ---
format_cell_formula <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  if (length(x) == 1) return(as.character(x))
  paste0("=", paste(x, collapse = "+"))
}

final_table <- bind_rows(lapply(split(long_df, long_df$sample_label), function(sample_df) {
  sample_name <- unique(sample_df$sample_label)[1]
  
  locus_df <- sample_df %>%
    group_by(locus, col_id) %>%
    summarise(
      cell_val = format_cell_formula(Reads),
      .groups = "drop"
    ) %>%
    pivot_wider(
      names_from  = col_id,
      values_from = cell_val
    )
  
  for (col in col_order) {
    if (!col %in% names(locus_df)) {
      locus_df[[col]] <- NA_character_
    }
  }
  
  locus_df <- locus_df[natural_order_vec(locus_df$locus), ] %>%
    select(locus, all_of(col_order))
  
  # Hlavičkový řádek pro vzorek (např. Sci_112)
  header_row <- as.data.frame(
    as.list(setNames(rep(NA_character_, length(col_order)), col_order)),
    stringsAsFactors = FALSE
  )
  header_row <- bind_cols(
    data.frame(locus = sample_name, stringsAsFactors = FALSE),
    header_row
  )
  
  bind_rows(header_row, locus_df)
}))

# --- 4. ULOŽENÍ DO EXCELU SE ŽIVÝMI VZORCI ---
wb <- createWorkbook()
addWorksheet(wb, "Vysledky")
writeData(wb, "Vysledky", final_table)

# Označí buňky začínající "=" jako excelové vzorce (formula)
for (r in seq_len(nrow(final_table))) {
  for (c in seq_along(col_order)) {
    col_name <- col_order[c]
    val <- final_table[[col_name]][r]
    if (!is.na(val) && startsWith(val, "=")) {
      writeFormula(
        wb,
        sheet = "Vysledky",
        x = val,
        startRow = r + 1, # +1 kvůli hlavičkovému řádku tabulky v Excelu
        startCol = which(names(final_table) == col_name)
      )
    }
  }
}

saveWorkbook(wb, "vysledky_knihovny.xlsx", overwrite = TRUE)
View(final_table)