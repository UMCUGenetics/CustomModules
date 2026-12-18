# Functions for creating violin plot PDF output

#' Preparing the intensities and Z-score dataframe.
#' Certain columns are removed, the HMDB_code and HMDB_name column are moved forward,
#' the avg_ctrls and sd_ctrls columns are renamed and the column type of all columns containing numbers
#' is changed to numeric.
#'
#' @param intensities_zscore_df: Dataframe with intensities, Z-scores and metabolite information for all
#'   samples (matrix)
#'
#' @return intensities_zscore_df: Dataframe containing intensities, Z-scores, HMDB IDs, HMDB names and
#'   renamed columns for mean and average of all controls
prepare_intensities_zscore_df <- function(intensities_zscore_df) {
  intensities_zscore_df <- intensities_zscore_df %>%
    select(-c(
      HMDB_name_all, HMDB_ID_all, sec_HMDB_ID, HMDB_key, sec_HMDB_ID_rlvnc, name,
      relevance, descr, origin, fluids, tissue, disease, pathway, nr_ctrls
    )) %>%
    relocate(c(HMDB_code, HMDB_name)) %>%
    rename(mean_controls = avg_ctrls, sd_controls = sd_ctrls) %>%
    mutate(across(!c(HMDB_name, HMDB_code), as.numeric))

  return(intensities_zscore_df)
}

#' Get all column names containing a specific prefix
#'
#' @param dataframe: Dataframe containing multiple columns with Z-scores (matrix)
#' @param prefix: Prefix to be searched in the column names, e.g. "P" or "C" (string)
#'
#' @return sample_colnames: Column names all containing the prefix (vector of strings)
get_colnames_by_prefix <- function(dataframe, prefix) {
  sample_colnames <- grep(paste0("^", prefix), colnames(dataframe), value = TRUE)
  # Remove Z-score columns from intensity_col_names
  if (any(grepl("_Zscore", sample_colnames))) {
    sample_colnames <- sample_colnames[-grep("_Zscore", sample_colnames)]
  }

  return(sample_colnames)
}

#' Remove the suffix from a vector of names
#'
#' @param vector_names: Names with or without a suffix (vector of strings)
#' @param suffix: Suffix to be removed (string)
#'
#' @return names_no_suffix: Unique names without the suffix (vector of strings)
remove_suffix_from_items <- function(vector_names, suffix) {
  names_no_suffix <- unique(gsub("_Zscore", "", vector_names))

  return(names_no_suffix)
}

#' Add Zscores for multiple ratios to the dataframe
#'
#' @param peakgroup_list: Dataframe containing intensities and Z-scores for all controls and patients (matrix)
#' @param metabolites_ratios_df: Dataframe containing numerators and denominators for all ratios (matrix)
#' @param all_sample_ids: Sample names for controls and patients (vector of strings)
#'
#' @return intensities_zscore_ratios_df: Dataframe containing intensities and Z-scores for all controls and patients
#'   for all metabolites and ratios (matrix)
add_zscores_ratios_to_df <- function(peakgroup_list, metabolites_ratios_df, all_sample_ids) {
  intensities_zscores_df <- prepare_intensities_zscore_df(peakgroup_list)

  # Calculate Z-scores for the ratios
  zscore_ratios_df <- calculate_zscore_ratios(metabolites_ratios_df, intensities_zscores_df, all_sample_ids)
  intensities_zscore_ratios_df <- rbind(intensities_zscores_df, zscore_ratios_df)

  return(intensities_zscore_ratios_df)
}

#' Calculate Z-scores for ratios
#'
#' @param metabolites_ratios_df: Dataframe containing numerators and denominators for all ratios (matrix)
#' @param intensities_zscores_df: Dataframe containing intensities and Z-scores for all samples (matrix)
#' @param intensity_col_names: Sample names (vector of strings)
#'
#' @return zscore_ratios_df: Dataframe containing Z-scores for all ratios for all samples (matrix)
calculate_zscore_ratios <- function(metabolites_ratios_df, intensities_zscores_df, intensity_col_names) {
  # Remove Z-score columns from intensity_col_names
  if (any(grepl("_Zscore", intensity_col_names))) {
    intensity_col_names <- intensity_col_names[-grep("_Zscore", intensity_col_names)]
  }

  # Create empty data frame for results
  zscore_ratios_df <- data.frame(matrix(
    ncol = ncol(intensities_zscores_df),
    nrow = nrow(metabolites_ratios_df)
  ))
  colnames(zscore_ratios_df) <- colnames(intensities_zscores_df)

  # Put HMDB info into first two columns of ratio_zscore_df
  zscore_ratios_df$HMDB_code <- metabolites_ratios_df$HMDB.code
  zscore_ratios_df$HMDB_name <- metabolites_ratios_df$Ratio_name

  # get the right column indices
  intensity_cols_index <- which(colnames(zscore_ratios_df) %in% intensity_col_names)
  control_intensities_cols_index <- grep("^C[^_]*$", colnames(intensities_zscores_df), perl = TRUE)
  samples_zscore_columns <- get_sample_ids_with_zscores(colnames(intensities_zscores_df), intensity_col_names)

  # Initialize
  mean_ratios_controls <- rep(0, nrow(metabolites_ratios_df))
  sd_ratios_controls <- rep(0, nrow(metabolites_ratios_df))

  control_intensities_cols_index <- grep("^C[^_]*$", colnames(intensities_zscores_df), perl = TRUE)
  samples_zscore_columns <- get_sample_ids_with_zscores(colnames(intensities_zscores_df), intensity_col_names)

  # Initialize
  mean_ratios_controls <- rep(0, nrow(metabolites_ratios_df))
  sd_ratios_controls <- rep(0, nrow(metabolites_ratios_df))

  for (row_index in seq_len(nrow(metabolites_ratios_df))) {
    # Get a list of intensities for the numerator
    numerator_intensities <- get_intensities_fraction_side(
      metabolites_ratios_df,
      row_index,
      intensities_zscores_df,
      "HMDB_numerator",
      intensity_col_names
    )
    # Get a list of intensities for the denominator
    denominator_intensities <- get_intensities_fraction_side(
      metabolites_ratios_df,
      row_index,
      intensities_zscores_df,
      "HMDB_denominator",
      intensity_col_names
    )
    # Calculate the intensity ratio for each sample
    zscore_ratios_df[row_index, intensity_cols_index] <- numerator_intensities / denominator_intensities
    # remove outliers in ratios
    control_ratios <- zscore_ratios_df[row_index, control_intensities_cols_index]
    mean_permetabolite <- mean(as.numeric(control_ratios))
    stdev_permetabolite <- sd(as.numeric(control_ratios))
    zscores_controls_permetabolite <- (control_ratios - mean_permetabolite) / stdev_permetabolite
    # Remove ratios in controls with a Z-score greater than 2 or less than -2
    if (sum(zscores_controls_permetabolite > 2 | zscores_controls_permetabolite < -2) > 0) {
      trimmed_control_intensities <- control_ratios[-which(zscores_controls_permetabolite > 2 |
                                                           zscores_controls_permetabolite < -2)]
    } else {
      trimmed_control_intensities <- control_ratios
    }
    mean_ratios_controls[row_index] <- mean(as.numeric(trimmed_control_intensities))
    sd_ratios_controls[row_index] <- sd(as.numeric(trimmed_control_intensities))
  }

  # Calculate Zscores for the ratios
  intensity_ratios_df <- zscore_ratios_df[, intensity_col_names]
  zscore_ratios_df[, samples_zscore_columns] <- (intensity_ratios_df - mean_ratios_controls) / sd_ratios_controls

  return(zscore_ratios_df)
}

#' Make and save violin plots for each patient in a PDF
#'
#' @param zscore_patients_df: Dataframe with Z-scores for all patient samples (matrix)
#' @param zscore_controls_df: Dataframe with Z-scores for all control samples (matrix)
#' @param zscore_pat_drugs_df: Dataframe with Z-scores for all patient samples for drug metabolites (matrix)
#' @param path_metabolite_groups: Path for the metabolite groups directories (string)
#' @param nr_plots_perpage: Number of metabolites on a plot per page (integer)
#' @param number_of_samples: Number of patient and control samples (list of integers)
#' @param run_name: Run name (string)
#' @param protocol_name: Protocol name (string)
#' @param explanation_violin_plot: Explanation of the violin plots (vector of strings)
#' @param data_previous_runs: Data from previous DIMS runs (matrix)
#' @param number_of_metabolites: Number of metabolites for the top and lowest table (list of integers)
make_and_save_violin_plot_pdfs <- function(
    zscore_patients_df,
    zscore_controls_df,
    zscore_pat_drugs_df,
    path_metabolite_groups,
    nr_plots_perpage,
    number_of_samples,
    run_name,
    protocol_name,
    explanation_violin_plot,
    data_previous_runs,
    number_of_metabolites) {
  # Get all patient IDs
  patient_col_names <- remove_suffix_from_items(get_colnames_by_prefix(zscore_patients_df, "P"), "_Zscore")
  # Get all files from metabolite_groups directory
  metabolite_dirs <- list.files(path = path_metabolite_groups, full.names = FALSE, recursive = FALSE)
  for (metabolite_dir in metabolite_dirs) {
    # Create a directory for the output PDFs
    pdf_dir <- paste0("./", metabolite_dir)
    dir.create(pdf_dir, showWarnings = FALSE)

    metab_list_all <- get_list_dataframes_from_dir(paste(path_metabolite_groups, metabolite_dir, sep = "/"))
    metab_interest_patients <- merge_metabolite_info_zscores(metab_list_all, zscore_patients_df)
    metab_interest_controls <- merge_metabolite_info_zscores(metab_list_all, zscore_controls_df)
    metab_perpage <- get_data_per_metabolite_class(
      metab_interest_patients,
      metab_interest_controls,
      nr_plots_perpage,
      number_of_samples$patients,
      number_of_samples$controls
    )

    # For Diagnostics metabolites to be saved in Helix
    if (grepl("Diagnost", pdf_dir)) {
      # Get table that combines DIMS results with metabolite classes/Helix table
      dims_lims_table <- prepare_lims_patient_data(metab_interest_patients, metab_list_all)
      # Check if run contains diagnostic patients (e.g. "P2024M")
      if (any(is_diagnostic_patients(dims_lims_table$Sample))) {
        # Transform dataframe for Helix output
        output_helix <- transform_metab_df_to_glims_df(protocol_name, dims_lims_table)
        # Round the Z-scores to 1 decimal
        output_helix$Amount <- round(output_helix$Amount, 1)
        # Save the DIMS Helix dataframe
        path_lims_file <- paste0("./output_GLIMS_", run_name, ".csv")
        write.csv(output_helix, path_lims_file, quote = FALSE, row.names = FALSE)
      }
    }

    # Make violin plots per patient
    for (patient_id in patient_col_names) {
      if (grepl("Diagnost", pdf_dir)) {
        # Make list of metabolites that exceed alarm values for this patient
        top_metabs_patient <- get_top_metabolites_df(patient_id, dims_lims_table)
        # For drugs: make list of top highest and lowest Z-scores for this patient
        top_drugs_patient <- prepare_toplist(
          patient_id,
          zscore_pat_drugs_df,
          number_of_metabolites$highest,
          number_of_metabolites$lowest
        )
        # For drugs: make list of top highest and lowest Z-scores for this patient
        top_drugs_patient <- prepare_toplist(
          patient_id,
          zscore_pat_drugs_df,
          number_of_metabolites$highest,
          number_of_metabolites$lowest
        )
      } else {
        # Make list of top highest and lowest Z-scores for this patient
        top_metabs_patient <- prepare_toplist(
          patient_id,
          zscore_patients_df,
          number_of_metabolites$highest,
          number_of_metabolites$lowest
        )
        # For drugs: make list of top highest and lowest Z-scores for this patient
        top_drugs_patient <- prepare_toplist(
          patient_id,
          zscore_pat_drugs_df,
          number_of_metabolites$highest,
          number_of_metabolites$lowest
        )
      }
      # Generate normal violin plots
      create_pdf_violin_plots(
        pdf_dir,
        patient_id,
        metab_perpage,
        top_metabs_patient,
        top_drugs_patient,
        explanation_violin_plot,
        data_previous_runs
      )
    }
  }
}

#' Get a list with dataframes for all of the metabolite group in a directory
#'
#' @param dir_with_subdirs: Directory containing txt files with metabolites per group (string)
#'
#' @return list_of_dataframes: Dataframes with info on metabolites (list of dataframes)
get_list_dataframes_from_dir <- function(dir_with_subdirs) {
  # Get a list of all metabolite files
  txt_files_paths <- list.files(dir_with_subdirs, pattern = "*.txt", recursive = FALSE, full.names = TRUE)
  # Put all metabolites into one list
  list_of_dataframes <- lapply(txt_files_paths, read.table, sep = "\t", header = TRUE, quote = "")
  names(list_of_dataframes) <- gsub(".txt", "", basename(txt_files_paths))

  return(list_of_dataframes)
}

#' Merge patient Z-scores with metabolite info
#'
#' @param list_df_metabolite_groups: Dataframes with metabolite information for different metabolite classes (list)
#' @param zscore_df: Dataframe with metabolite Z-scores for all patient (matrix)
#'
#' @return list_dfs_metabs_info_zscores: Dataframes for each metabolite class
#'   containing info and zscores for all samples (list)
merge_metabolite_info_zscores <- function(list_df_metabolite_groups, zscore_df) {
  # Remove HMDB_name column and "_Zscore" from column (patient) names
  zscore_df <- zscore_df %>%
    select(-HMDB_name)

  # Put data into pages, max 20 violin plots per page in PDF
  list_dfs_metabs_info_zscores <- list()

  for (metabolite_class in names(list_df_metabolite_groups)) {
    # Select the metabolite_class dataframe and select the HMDB_code and HMDB_name columns
    metabolite_info_df <- list_df_metabolite_groups[[metabolite_class]] %>% select(HMDB_code, HMDB_name)

    # Pad or truncate the HMDB names
    metabolite_info_df <- pad_truncate_hmdb_names(metabolite_info_df, 45, " ")

    # Join metabolite info with the Z-score dataframe
    metabolite_zscore_df <- metabolite_info_df %>%
      inner_join(zscore_df, by = "HMDB_code") %>%
      select(-HMDB_code)

    # Put the data frame in long format
    metabolite_zscore_df_long <- reshape2::melt(
      metabolite_zscore_df,
      id.vars = "HMDB_name",
      variable.name = "Sample",
      value.name = "Z_score"
    )
    # Add the dataframe sorted on HMDB_name to a list
    list_dfs_metabs_info_zscores[[metabolite_class]] <- metabolite_zscore_df_long
  }

  return(list_dfs_metabs_info_zscores)
}

#' Combine patient and control data for each page of the violin plot pdf
#'
#' @param metab_interest_patients: Dataframes with data for each metabolite and patient (list)
#' @param metab_interest_controls:  Dataframes with data for each metabolite and control (list)
#' @param number_of_plots_per_page: Number of plots per page in the violinplot pdf (integer)
#' @param number_of_patients: Number of patients (integer)
#' @param number_of_controls: Number of controls (integer)
#'
#' @return list_metabolite_df_per_page: Dataframes with metabolite Z-scores for each patient and control,
#'   the length of list is the number of pages for the violin plot pdf (list)
get_data_per_metabolite_class <- function(
    metab_interest_patients,
    metab_interest_controls,
    number_of_plots_per_page,
    number_of_patients,
    number_of_controls) {
  list_metabolite_df_per_page <- list()
  metabolite_categories <- c()

  for (metabolite_class in names(metab_interest_patients)) {
    # Get the data for patients and controls for the metab_interest_sorted list
    metabolite_class_patients_df <- metab_interest_patients[[metabolite_class]]
    metabolite_class_controls_df <- metab_interest_controls[[metabolite_class]]

    # Get all metabolites and create list with HMDB names of max nr_plots_perpage long
    metabolites <- unique(metabolite_class_patients_df$HMDB_name)
    metabolites_in_chunks <- split(metabolites, ceiling(seq_along(metabolites) / number_of_plots_per_page))
    number_of_chunks_metabolites <- length(metabolites_in_chunks)

    # Get a list of plot data per page
    page_plot_data_list <- get_list_page_plot_data(
      metabolites_in_chunks,
      metabolite_class_patients_df,
      metabolite_class_controls_df,
      number_of_plots_per_page
    )

    # Add new items to main list
    list_metabolite_df_per_page <- append(list_metabolite_df_per_page, page_plot_data_list)
    # Create list of page headers
    metabolite_categories <- c(metabolite_categories, paste(metabolite_class, seq(number_of_chunks_metabolites), sep = "_"))
  }
  # Add page headers to list
  names(list_metabolite_df_per_page) <- metabolite_categories

  return(list_metabolite_df_per_page)
}

#' Get patient data to be uploaded to LIMS
#'
#' @param list_dfs_metab_classes_zscores: list of dataframes with metabolite Z-scores for each sample/patient (list)
#' @param list_metabolite_classes: list of tables with metabolites for LIMS and violin plots (list)
#'
#' @return df_zscores_to_lims: dataframe with patient data with only metabolites for LIMS and violin plots
#'   with LIMS name, high/low Z-score cutoffs
prepare_lims_patient_data <- function(list_dfs_metab_classes_zscores, list_metabolite_classes) {
  # Combine Z-scores of metab groups together
  metabolite_zscore_dataframe <- bind_rows(list_dfs_metab_classes_zscores)

  # Change the Sample column to characters, trim HMDB_name and split HMDB_name in new column
  metabolite_zscore_dataframe <- metabolite_zscore_dataframe %>%
    mutate(
      Sample = as.character(Sample),
      HMDB_name = str_trim(HMDB_name, "right"),
      HMDB_name_split = str_split_fixed(HMDB_name, "nitine;", 2)[, 1]
    )

  # Combine metabolite classes
  dims_lims_metabolite_df <- bind_rows(list_metabolite_classes)

  # Filter for LIMS metabolites and split HMDB_name column for matching with metabolite_zscore_dataframe
  dims_lims_metabolite_df <- dims_lims_metabolite_df %>%
    filter(Helix == "ja") %>%
    mutate(HMDB_name_split = str_split_fixed(HMDB_name, "nitine;", 2)[, 1]) %>%
    select(HMDB_name_split, Helix_naam, high_zscore, low_zscore)

  # Filter DIMS results for metabolites for Helix and combine Helix info
  df_zscores_to_lims <- metabolite_zscore_dataframe %>%
    filter(HMDB_name_split %in% dims_lims_metabolite_df$HMDB_name_split) %>%
    left_join(dims_lims_metabolite_df, by = join_by(HMDB_name_split)) %>%
    select(HMDB_name, Sample, Z_score, Helix_naam, high_zscore, low_zscore)

  return(df_zscores_to_lims)
}

#' Getting the intensities for calculating ratio Z-scores
#' Retrieving a vector of intensities for a particular fraction side of the ratios for all samples.
#'
#' @param ratios_metabs_df: Dataframe with HMDB codes for the ratios (matrix)
#' @param row_index: Index of the row in the ratios_metabs_df (integer)
#' @param intensities_zscore_df: Dataframe with intensities for each sample (matrix)
#' @param fraction_side: Either numerator or denominator, which side of the fraction (string)
#' @param intensity_cols: Names of the columns that contain the intensities (vector of strings)
#'
#' @return fraction_side_intensity: Intensities (vector of floats)
get_intensities_fraction_side <- function(ratios_metabs_df, row_index, intensities_zscore_df, fraction_side, intensity_cols) {
  # Get the HMDB ID(s) for the given fraction side
  fraction_side_hmdb_ids <- ratios_metabs_df[row_index, fraction_side]
  if (grepl("plus", fraction_side_hmdb_ids)) {
    # If fraction side contains "plus", split to get both HMDB IDs
    fraction_side_hmdb_id_list <- strsplit(fraction_side_hmdb_ids, "plus")[[1]]
    # Get intensities for both HMDB IDs for all samples
    fraction_side_intensity_list <- intensities_zscore_df %>%
      filter(HMDB_code %in% fraction_side_hmdb_id_list) %>%
      select(any_of(intensity_cols))
    # Sum intensities to 1 intensity per samples
    fraction_side_intensity <- apply(fraction_side_intensity_list, 2, sum)
  } else if (fraction_side_hmdb_ids == "one") {
    # Set intensity to 1
    fraction_side_intensity <- 1
  } else {
    # Get intensities of the HMDB ID for all samples
    fraction_side_intensity <- intensities_zscore_df %>%
      filter(HMDB_code == fraction_side_hmdb_ids) %>%
      select(any_of(intensity_cols))
  }
  # Vector of intensities for all samples
  fraction_side_intensity <- as.numeric(fraction_side_intensity)

  return(fraction_side_intensity)
}

#' Get the sample IDs for columns that have Z-score and intensities
#'
#' @param colnames_zscore_cols: Column names from the dataframe containing Z-scores (vector of strings)
#' @param colnames_intensity_cols: Sample names from the dataframe containing intensities (vector of strings)
#'
#' @return colnames_intersect: Sample names that are in both input vectors, ending on "_Zscore" (vector of strings)
get_sample_ids_with_zscores <- function(colnames_zscore_cols, colnames_intensity_cols) {
  colnames_intersect <- intersect(
    paste0(colnames_intensity_cols, "_Zscore"),
    grep("_Zscore", colnames_zscore_cols, value = TRUE)
  )

  return(colnames_intersect)
}

#' Pad or truncate HMDB names to a fixed width
#' Add spaces or remove HMDB name characters till the length of the name equals the 'width'
#'
#' @param metabolite_info_df: A dataframe containing columns `HMDB_code` and `HMDB_name` (matrix)
#' @param width: Target width for the display names. Default is 45 (integer)
#' @param pad_character: Single character used for padding. Default is a space `" "` (string)
#'
#' @return metabolite_info_df: Dataframe where the HMDB names are transformed (matrix)
pad_truncate_hmdb_names <- function(metabolite_info_df, width, pad_character) {
  # Change the HMDB_name column so all names have 45 characters
  # Remove characters if name is longer and add "..."
  # Add empty spaces till 45 charachters if name is shorter
  # Keep the name if name is exactly 45 characters
  keep_lenght <- width - 3
  metabolite_info_df <- metabolite_info_df %>% mutate(HMDB_name = case_when(
    str_length(HMDB_name) > width ~ str_c(str_sub(HMDB_name, 1, keep_lenght), "..."),
    str_length(HMDB_name) < width ~ str_pad(HMDB_name, width, side = "right", pad = pad_character),
    TRUE ~ HMDB_name
  ))
  return(metabolite_info_df)
}

#' Get a list of dataframes for each chunk of list of metabolites
#' For each chunk, get a dataframe containing the metabolites in that chunk and add it to the list
#'
#' @param metabolites_in_chunks: List of metabolites (list of vectors of strings)
#' @param metabolite_class_patients_df: Dataframe of Z-scores for all patients (matrix)
#' @param metabolite_class_controls_df: Dataframe of Z-scores for all controls (matrix)
#' @param number_of_plots_per_page: Number of metabolites per plot per page (integer)
#'
#' @return patients_controls_df_chunk: List of dataframes containing Z-scores (list of matrices)
get_list_page_plot_data <- function(
    metabolites_in_chunks,
    metabolite_class_patients_df,
    metabolite_class_controls_df,
    number_of_plots_per_page) {
  # For each chunk, get a dataframe containing the metabolites and add to a list
  page_plot_data_list <- lapply(metabolites_in_chunks, function(metabolite_names_chunk) {
    patients_df_chunk <- metabolite_class_patients_df %>% filter(HMDB_name %in% metabolite_names_chunk)
    controls_df_chunk <- metabolite_class_controls_df %>% filter(HMDB_name %in% metabolite_names_chunk)

    # Combine both dataframes
    patients_controls_df_chunk <- rbind(patients_df_chunk, controls_df_chunk)
    metabolite_order <- make_metabolite_order(number_of_plots_per_page, metabolite_names_chunk)

    # Set the order of the metabolites for the violin plots
    attr(patients_controls_df_chunk, "y_order") <- rev(metabolite_order)

    return(patients_controls_df_chunk)
  })
}

#' Make the order of metabolites for the violin plots
#' Create the order of metabolites and add empty strings if the number of metabolites is lower than
#' the number of plots per page.
#'
#' @param number_of_plots_per_page: Number of metabolites per plot per page (integer)
#' @param metabolite_names_chunk: List of metabolites (list of vectors of strings)
#'
#' @return metabolite_order: All metabolites and possibly empty strings (vector of strings)
make_metabolite_order <- function(number_of_plots_per_page, metabolite_names_chunk) {
  # Add empty dummy's to extend the number of metabs to the nr_plots_perpage
  number_of_plots_missing <- number_of_plots_per_page - length(metabolite_names_chunk)
  if (number_of_plots_missing > 0) {
    dummy_names <- paste0(" ", strrep(" ", seq_len(number_of_plots_missing)))
    metabolite_order <- c(metabolite_names_chunk, dummy_names)
  } else {
    metabolite_order <- metabolite_names_chunk
  }

  return(metabolite_order)
}

#' Check for Diagnostics patients with correct patient number starting with P and 12 numbers
#'
#' @param patient_column: Column names from dataframe (vector of strings)
#'
#' @return diagnostic_patients: Vector with TRUE or FALSE for each element (vector of booleans)
is_diagnostic_patients <- function(patient_column) {
  diagnostic_patients <- grepl("^P[0-9]{12}", patient_column)

  return(diagnostic_patients)
}

#' Get the output dataframe for GLIMS
#'
#' @param protocol_name: Protocol name (string)
#' @param df_metabs_lims: Dataframe with metabolite Z-scores for patients (matrix)
#'
#' @return: dataframe with patient metabolite Z-scores in correct format for GLIMS
transform_metab_df_to_glims_df <- function(protocol_name, df_metabs_lims) {
  # Remove positive controls
  df_metabs_lims <- df_metabs_lims %>% filter(is_diagnostic_patients(Sample))

  # Add 'Vial' column, each patient has unique ID
  df_metabs_lims <- df_metabs_lims %>%
    group_by(Sample) %>%
    mutate(Vial = cur_group_id()) %>%
    ungroup()

  # Split patient number into labnummer and Onderzoeksnummer
  df_metabs_lims <- add_lab_id_and_onderzoeksnr(df_metabs_lims)

  # Add column with protocol name
  df_metabs_lims$Protocol <- protocol_name

  # Change name Z_score and Helix_naam columns to Amount and Name
  change_columns <- c(Amount = "Z_score", Name = "Helix_naam")
  df_metabs_lims <- df_metabs_lims %>% rename(all_of(change_columns))

  # Select only necessary columns and set them in correct order
  df_metabs_lims <- df_metabs_lims %>%
    select(c(Vial, labnummer, Onderzoeksnummer, Protocol, Name, Amount)) %>%
    mutate(
      Amount = round(Amount, digits = 3)
    )

  # Remove duplicate patient-metabolite combinations
  df_metabs_lims <- df_metabs_lims %>%
    group_by(Onderzoeksnummer, Name) %>%
    distinct() %>%
    ungroup()

  return(df_metabs_lims)
}

#' Adding labnummer and Onderzoeksnummer to a dataframe
#'
#' @param df_metabs_lims: Dataframe with patient data to be uploaded to Helix (matrix)
#'
#' @return df_metabs_helix: Same dataframe with labnummer and Onderzoeksnummer columns (matrix)
add_lab_id_and_onderzoeksnr <- function(df_metabs_lims) {
  # Remove "P" and ".1" from the Sample id
  df_metabs_lims <- df_metabs_lims %>%
    mutate(
      labnummer = stringr::str_remove_all(Sample, "^P|\\.[0-9]*"),
      Onderzoeksnummer = labnummer
    )
  }

  return(df_metabs_lims)
}

#' Create a dataframe with all metabolites that exceed the min and max Z-score cutoffs
#'
#' @param patient_name: Patient name (string)
#' @param dims_lims_table: Dataframe with metabolite Z-scores for each patient and Helix info (matrix)
#'
#' @return top_metab_patient: Dataframe with metabolites that exceed the min and max Z-score cutoffs
#'   for the selected patient (matrix)
get_top_metabolites_df <- function(patient_name, dims_lims_table) {
  # Extract data for patient of interest (patient_name)
  patient_metabs_helix <- dims_lims_table %>%
    filter(Sample == patient_name) %>%
    mutate(Z_score = round(Z_score, 2))

  patient_high_df <- patient_metabs_helix %>% filter(Z_score > high_zscore)
  patient_low_df <- patient_metabs_helix %>% filter(Z_score < low_zscore)

  if (nrow(patient_high_df) > 0 || nrow(patient_low_df) > 0) {
    # Sort tables on zscore
    patient_high_df <- patient_high_df %>%
      arrange(desc(Z_score)) %>%
      select(c(HMDB_name, Z_score))
    patient_low_df <- patient_low_df %>%
      arrange(Z_score) %>%
      select(c(HMDB_name, Z_score))
  }
  # Add lines for increased, decreased
  line_increased <- c("Increased", "")
  line_decreased <- c("Decreased", "")

  # Combine the two lists
  top_metab_patient <- rbind(line_increased, patient_high_df, line_decreased, patient_low_df)

  # Remove row names
  rownames(top_metab_patient) <- NULL
  # Change column names for display
  colnames(top_metab_patient) <- c("Metabolite", "Z-score")

  return(top_metab_patient)
}

#' Create a dataframe with the top 20 highest and top 10 lowest metabolites per patient
#'
#' @param patient_id: Patient name (string)
#' @param zscore_patients: Dataframe with metabolite Z-scores per patient (matrix)
#' @param num_of_highest_metabolites: Number of metabolites with highest Z-scores to display in the table (numeric)
#' @param num_of_lowest_metabolites: Number of metabolites with lowest Z-scores to display in the table (numeric)
#'
#' @return top_metab_patient: Dataframe with 30 metabolites and Z-scores (matrix)
prepare_toplist <- function(patient_id, zscore_patients, num_of_highest_metabolites, num_of_lowest_metabolites) {
  patient_df <- zscore_patients %>%
    select(HMDB_code, HMDB_name, !!sym(patient_id)) %>%
    arrange(!!sym(patient_id))

  # Get lowest Zscores
  patient_df_low <- patient_df[1:num_of_lowest_metabolites, ]
  patient_df_low <- patient_df_low %>% mutate(across(!!sym(patient_id), ~ round(.x, 2)))

  # Get highest Zscores
  patient_df_high <- patient_df[nrow(patient_df):(nrow(patient_df) - num_of_highest_metabolites + 1), ]
  patient_df_high <- patient_df_high %>% mutate(across(!!sym(patient_id), ~ round(.x, 2)))

  # Add lines for increased, decreased
  extra_line1 <- c("Increased", "", "")
  extra_line2 <- c("Decreased", "", "")
  top_metab_patient <- rbind(extra_line1, patient_df_high, extra_line2, patient_df_low)
  # Remove row names
  rownames(top_metab_patient) <- NULL

  # Change column names for display
  colnames(top_metab_patient) <- c("HMDB_ID", "Metabolite", "Z-score")

  return(top_metab_patient)
}

#' Create an overview plot (lollipop plot) for all diagnostics metabolites
#'
#' @param patient_zscore_df: Dataframe with metabolite Z-scores per patient (matrix)
#' @param patient_id: Patient code (string)
create_overview_plot <- function(patient_zscore_df, patient_id) {
  patient_zscore_df$HMDB_name <- factor(
    patient_zscore_df$HMDB_name,
    levels = rev(patient_zscore_df$HMDB_name)
  )
  # Add class for legend
  patient_zscore_df$class <- "amino_acids"
  patient_zscore_df$class[grep("nitine", patient_zscore_df$HMDB_name)] <- "acyl_carnitines"
  patient_zscore_df$class[grep("Crea", patient_zscore_df$HMDB_name)] <- "crea_gua"
  patient_zscore_df$class[grep("Gua", patient_zscore_df$HMDB_name)] <- "crea_gua"

  gglolli <- ggplot(patient_zscore_df, aes(x = Z_score_capped, y = HMDB_name, color = class)) +
    # Lollipop stems
    geom_segment(
      aes(x = 0, xend = Z_score_capped, y = HMDB_name, yend = HMDB_name),
      linewidth = 1
    ) +
    # Points
    geom_point(size = 2) +
    # Label extreme values
    geom_text(
      data = subset(patient_zscore_df, Z_score_capped == 20 | Z_score_capped == -5),
      aes(label = round(Z_score, 2)),
      vjust = ifelse(subset(patient_zscore_df, Z_score_capped == 20 | Z_score_capped == -5)$Z_score_capped > 0, -0.5, -0.5),
      size = 3,
      show.legend = FALSE
    ) +
    scale_color_manual(
      values = c(
        acyl_carnitines = "#F05A54",
        amino_acids     = "#1FA638",
        crea_gua        = "#4C78E5"
      )
    ) +
    labs(
      title = paste0("Z-scores for patient ", patient_id),
      x = "Z_score",
      y = NULL,
      color = "class"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major.y = element_line(colour = "grey85"),
      panel.grid.major.x = element_line(colour = "grey85"),
      axis.text.y = element_text(size = 6, hjust = 1, family = "Courier"),
      plot.title = element_text(size = 12),
      legend.position = "none"
    ) +
    # Limit the x-axis to between -5 and 20
    xlim(-5, 20)

  return(gglolli)
}

#' Add a table with top deviating metabolites for a patient to pdf
#'
#' @param top_metab_patient: dataframe with metabolites and Z-scores for a patient (dataframe)
#' @param patient_id: patient code (string)
#' @param table_theme: lay-out for table (list)
#' @param list_type: label indicating whether the table lists metabolites or drugs (string)
add_table_to_pdf <- function(top_metab_patient, patient_id, table_theme, list_type = "metab") {
  max_rows_per_page <- 35
  total_rows <- nrow(top_metab_patient)
  number_of_pages <- ceiling(total_rows / max_rows_per_page)

  for (page in seq(number_of_pages)) {
    start_row <- (page - 1) * max_rows_per_page + 1
    end_row <- min(page * max_rows_per_page, total_rows)
    page_data <- top_metab_patient[start_row:end_row, ]

    table_grob <- tableGrob(page_data, theme = table_theme, rows = NULL)
    if (list_type == "drug") {
      table_title <- paste0("Top deviating drug metabolites for patient: ", patient_id)
    } else {
      table_title <- paste0("Top deviating metabolites for patient: ", patient_id)
    }

    grid.arrange(
      table_grob,
      top = table_title
    )
  }
}

#' Add data from previous runs (min, max, 5%, 95%) to patient_zscore_df
#'
#' @param patient_zscore_df: dataframe with metabolite Z-scores per patient (dataframe)
#' @param data_previous_runs: data from previous DIMS runs (matrix)
#'
#' @return patient_zscore_df: dataframe with metabolite Z-scores and info from previous runs (dataframe)
add_previous_runs <- function(patient_zscore_df, data_previous_runs) {
  data_previous_runs <- as.data.frame(data_previous_runs)
  for (row_nr in 1:nrow(patient_zscore_df)) {
    # Match data from previous run to data from current run based on common name
    common_name <- trimws(patient_zscore_df$HMDB_name[row_nr])
    find_rownr <- which(data_previous_runs$common_name == common_name)
    # Add mean, min, max and 5-95% interval of data from previous runs
    if (length(find_rownr) == 1) {
      patient_zscore_df[row_nr, c("mean", "min", "max", "min95", "max95")] <-
        data_previous_runs[find_rownr, c("average_patients", "min", "max", "min95", "max95")]
    }
  }

  return(patient_zscore_df)
}

#' Create a pdf with table with metabolites and violin plots
#'
#' @param pdf_dir: Location for saving the pdf file (string)
#' @param patient_id: Patient name (string)
#' @param metab_perpage: List of dataframes, each dataframe contains data for a page in de pdf (list)
#' @param top_metab_patient: Dataframe with increased and decreased metabolites for this patient (matrix)
#' @param top_drugs_patient: Dataframe with increased and decreased drug metabolites for this patient (matrix)
#' @param explanation_violin_plot: Text that explains the violin plots and the pipeline version (vector of strings)
#' @param data_previous_runs: Data from previous DIMS runs, not used for dIEM plots (matrix)
create_pdf_violin_plots <- function(pdf_dir, patient_id, metab_perpage, top_metab_patient, top_drugs_patient, explanation_violin_plot, data_previous_runs = NULL) {
  # Set parameters for plots
  plot_height <- 9.6
  plot_width <- 6

  # Get the names and numbers in the table aligned
  table_theme <- ttheme_default(
    core = list(fg_params = list(hjust = 0, x = 0.05, fontsize = 6)),
    colhead = list(fg_params = list(fontsize = 8, fontface = "bold"))
  )

  # Patient plots, create the PDF device
  patient_id_sub <- patient_id
  prefix <- ""
  suffix <- ""
  if (grepl("Diagnost", pdf_dir) && is_diagnostic_patients(patient_id)) {
    suffix <- "_DIMS_DIAGP"
    # Substitute P and M in P2020M00001 into right format for Helix
    patient_id_sub <- stringr::str_remove_all(patient_id, "^P|\\.[0-9]*")
  } else if (grepl("Diagnost", pdf_dir)) {
    prefix <- "Dx_"
  } else if (grepl("IEM", pdf_dir)) {
    prefix <- "IEM_"
  } else {
    prefix <- "R_"
  }

  pdf(paste0(pdf_dir, "/", prefix, patient_id_sub, suffix, ".pdf"),
    onefile = TRUE,
    width = plot_width,
    height = plot_height
  )

  # Page headers:
  page_headers <- names(metab_perpage)

  # Put table into PDF file, if not empty
  if (!is.null(dim(top_metab_patient))) {
    add_table_to_pdf(top_metab_patient, patient_id_sub, table_theme)
  }

  # If Diagnostics, then plot lollipop plot first, then violin plots.
  if (grepl("Diagnost", pdf_dir)) {
    violinplot_list <- list()
    patient_allmetabs_df <- as.data.frame(matrix(nrow = 0, ncol = 4))
    colnames(patient_allmetabs_df) <- c("HMDB_name", "Sample", "Z_score", "Z_score_original")
    for (metab_class in names(metab_perpage)) {
      # Extract list of metabolites to plot on a page
      metab_zscores_df <- metab_perpage[[metab_class]]
      # Copy Z-scores to Z_score_capped for displaying values
      metab_zscores_df$Z_score_capped <- metab_zscores_df$Z_score
      # Cap Z-scores under -5 to -5 and above 20 to 20
      metab_zscores_df <- metab_zscores_df %>%
        mutate(Z_score_capped = pmin(pmax(Z_score_capped, -5), 20))

      # Extract original data for patient of interest (pt_name)
      patient_zscore_df <- metab_zscores_df %>%
        filter(Sample == patient_id)
      # Add information for 5-95% interval of data from previous runs
      if (!is.null(data_previous_runs)) {
        patient_zscore_df <- add_previous_runs(patient_zscore_df, data_previous_runs)
      }
      patient_allmetabs_df <- rbind(patient_allmetabs_df, patient_zscore_df)

      # Remove patient of interest and retain only other patient data
      metab_zscores_df <- metab_zscores_df %>%
        filter(Sample != patient_id)

      # Subtitle per page
      sub_perpage <- gsub("_", " ", metab_class)
      # For IEM plots, put subtitle on two lines
      sub_perpage <- gsub("probability", "\nprobability", sub_perpage)

      ggplot_object <- create_violin_plot(metab_zscores_df, patient_zscore_df, sub_perpage, patient_id)
      violinplot_list <- append(violinplot_list, list(ggplot_object))
    }

    # Put plots into PDF
    lollipop_plot <- create_overview_plot(patient_allmetabs_df, patient_id)
    print(lollipop_plot)

    # Add violin plots
    for (plot_index in 1:length(violinplot_list)) {
      print(violinplot_list[[plot_index]])
    }
  }

  # put table of drugs into PDF file, if not empty
  if (!is.null(top_drugs_patient) && nrow(top_drugs_patient) > 0) {
    add_table_to_pdf(top_drugs_patient, patient_id_sub, table_theme, "drug")
  }

  # Add explanation_violin_plot of violin plots, version number etc.
  plot(NA, xlim = c(0, 5), ylim = c(0, 5), bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  if (length(explanation_violin_plot) > 0) {
    text(0.2, 5, explanation_violin_plot[1], pos = 4, cex = 0.8)
    for (line_index in 2:length(explanation_violin_plot)) {
      text_y_position <- 5 - (line_index * 0.2)
      text(-0.2, text_y_position, explanation_violin_plot[line_index], pos = 4, cex = 0.5)
    }
  }

  # Close the PDF file
  dev.off()
}

#' Create violin plots
#'
#' @param metab_zscores_df: Dataframe with Z-scores for all samples (matrix)
#' @param patient_zscore_df: Dataframe with Z-scores for the specified patient (matrix)
#' @param sub_perpage: Subtitle of the page (string)
#' @param patient_id: Patient id of the selected patient (string)
#'
#' @return ggplot_object: Violin plot of metabolites that highlights the selected patient (ggplot object)
create_violin_plot <- function(metab_zscores_df, patient_zscore_df, sub_perpage, patient_id) {
  fontsize <- 1
  circlesize <- 0.8
  # Set colors for the violinplot: green, blue, blue/purple, purple, orange, red
  colors_plot <- c("#22E4AC", "#00B0F0", "#504FFF", "#A704FD", "#F36265", "#DA0641")

  y_order <- attr(metab_zscores_df, "y_order")
  
  metab_zscores_df <- metab_zscores_df %>%
    mutate(HMDB_name = factor(HMDB_name, levels = y_order)) %>%
    arrange(HMDB_name)
  
  patient_zscore_df <- patient_zscore_df %>%
    mutate(HMDB_name = factor(HMDB_name, levels = y_order)) %>%
    arrange(HMDB_name)
  
  # Find y-axis values for each metabolite
  if (any(grepl("min95", colnames(patient_zscore_df)))) {
    rectange_df <- patient_zscore_df |>
      dplyr::distinct(HMDB_name, min95, max95) |>
      dplyr::mutate(
        y = match(HMDB_name, y_order),
        ymin = y - 0.4,
        ymax = y + 0.4
      )
  } else {
    rectange_df <- patient_zscore_df
    rectange_df[c("min95", "max95", "y", "ymin", "ymax")] <- 0
  }

  ggplot_object <- ggplot(metab_zscores_df, aes(x = Z_score, y = HMDB_name)) +
    geom_rect(
      data = rectange_df,
      aes(
        xmin = min95,
        xmax = max95,
        ymin = ymin,
        ymax = ymax
      ),
      inherit.aes = FALSE,
      fill = "blue",
      alpha = 0.15,
      colour = NA
    ) +
    # Make violin plots
    geom_violin(scale = "width", na.rm = TRUE) +
    # Add Z-score for the selected patient, shape=22 gives square for patient of interest
    geom_point(
      data = patient_zscore_df, aes(color = Z_score_capped),
      size = 3.5 * circlesize, shape = 22, fill = "white", na.rm = TRUE
    ) +
    # Add the Z-score at the right side of the plot
    geom_text(
      data = patient_zscore_df,
      aes(16, label = paste0("Z=", round(Z_score, 2))),
      hjust = "left", vjust = +0.2, size = 3, na.rm = TRUE
    ) +
    # Set colour for the Z-score of the selected patient
    scale_fill_gradientn(
      colors = colors_plot, values = NULL, space = "Lab",
      na.value = "grey50", guide = "colourbar", aesthetics = "colour"
    ) +
    # Add labels to the axis
    labs(x = "Z-scores", y = "Metabolites", subtitle = sub_perpage, color = "z-score") +
    # Add a title to the page
    ggtitle(label = paste0("Results for patient ", patient_id)) +
    # Set theme: size and font type of y-axis labels, remove legend and make the
    theme(
      axis.text.y = element_text(family = "Courier", size = 6),
      legend.position = "none",
      plot.caption = element_text(size = rel(fontsize))
    ) +
    # Set y-axis to set order
    scale_y_discrete(limits = y_order) +
    # Limit the x-axis to between -5 and 20
    xlim(-5, 20) +
    # Set grey vertical lines at -2 and 2
    geom_vline(xintercept = c(-2, 2), col = "grey", lwd = 0.5, lty = 2)

  return(ggplot_object)
}

#' Run the dIEM algorithm
#'
#' Calculates a dIEM score for each disease (IEM) and each patient, based on the Z-scores of the expected biomarkers.
#'
#' The algorithms performs the following steps:
#' 1. Z-scores are set to zero for metabolites that do not contribute:
#'    indispensable metabolites that should be increased with a Z-score <= 1.6,
#'    and indispensable metabolites that should be descreased with a Z-score >= -1.2
#' 2. Per metabolite a score is calculated: score = Z-scre * Change_Weight
#'    Change_Weight is 1 if the marker should be increased or -1.5 if the marker should be decreased.
#' 3. Per disease, all metabolite scores are summed.
#'
#' @section Version history:
#' v1.0.0: adapted from Haijes et al. (DOI: 10.3390/ijms21030979)
#' v1.1.0 (current): simplified - metabolite ranking removed and the score calculation reduced to Z-score * Change_Weight
#'
#' @param expected_biomarkers_df: dataframe with expected biomarkers per IEM (dataframe)
#' @param zscore_patients_df: dataframe containing Z-scores for patient (dataframe)
#' @param sample_cols: vector containing column names with Z-scores for patients (vector)
#'
#' @returns diagnostic_score_df: a dataframe with scores for IEMs for each patient (dataframe)
run_diem_algorithm <- function(expected_biomarkers_df, zscore_patients_df, sample_cols) {
  zscore_expected_df <- merge(
    x = expected_biomarkers_df,
    y = zscore_patients_df,
    by.x = c("HMDB_code"),
    by.y = c("HMDB_code")
  )

  zscore_expected_df <- zscore_expected_df %>%
    select(HMDB_code, Disease, Change, Change_Weight, Dispensability, all_of(sample_cols))

  # Change Z-score to zero for specific cases
  zscore_expected_df <- zscore_expected_df %>%
    mutate(across(
      all_of(sample_cols),
      ~ case_when(
        Change == "Increase" & Dispensability == "Indispensable" & .x <= 1.6 ~ 0,
        Change == "Decrease" & Dispensability == "Indispensable" & .x >= -1.2 ~ 0,
        TRUE ~ .x
      )
    ))

  # Calculation of the metabolite score = Z-score * Change_Weight
  metabolite_score_df <- zscore_expected_df %>% mutate(across(all_of(sample_cols), ~ .x * as.numeric(Change_Weight)))

  # Summarising all metabolite scores for each disease.
  diagnostic_score_df <- metabolite_score_df %>%
    select(Disease, all_of(sample_cols)) %>%
    group_by(Disease) %>%
    summarise(
      across(all_of(sample_cols), ~ sum(.x, na.rm = TRUE)),
      .groups = "drop"
    )

  return(diagnostic_score_df)
}

#' Save the probability score dataframe to an Excel file
#'
#' @param probability_score: Dataframe containing probability scores for each patient (matrix)
#' @param run_name: Name of the run, to be included in the file name (string)
save_prob_scores_to_excel <- function(probability_score, run_name) {
  # Create conditional formatting for output Excel sheet. Colors according to values.
  wb <- createWorkbook()
  addWorksheet(wb, "Probability Scores")
  writeData(wb, "Probability Scores", probability_score)
  conditionalFormatting(wb, "Probability Scores",
    cols = 2:ncol(probability_score), rows = seq_len(nrow(probability_score)),
    type = "colourScale", style = c("white", "#FFFDA2", "red"), rule = c(1, 10, 100)
  )
  saveWorkbook(wb, file = paste0("./dIEM_algoritme_output_", run_name, ".xlsx"), overwrite = TRUE)
  rm(wb)
}

#' Make and save dIEM plots
#'
#' @param diem_probability_score: Dataframe with dIEM probability scores (matrix)
#' @param patient_col_names: All patient column names (vector of strings)
#' @param expected_biomarkers_df: Dataframe with information for HMDB codes about IEMs (matrix)
#' @param zscore_patients_df: Dataframe containing Z-scores for all patients (matrix)
#' @param zscore_controls_df: Dataframe containing Z-scores for all controls (matrix)
#' @param nr_plots_perpage: Number of metabolites per page (integer)
#' @param number_of_samples: Number of patients and controls (list of integers)
#' @param number_of_metabolites: Number of metabolites for the top and lowest table (list of integers)
#' @param iem_variables: Top number of IEMs and threshold for dIEM (list of integers)
#' @param explanation_violin_plot: Text that explains the violin plots and the pipeline version (vector of strings)
#'
#' @return patient_no_iem: Patient IDs for which no IEM data is available (vector of strings)
make_and_save_diem_plots <- function(
    diem_probability_score,
    patient_col_names,
    expected_biomarkers_df,
    zscore_patients_df,
    zscore_controls_df,
    nr_plots_perpage,
    number_of_samples,
    number_of_metabolites,
    iem_variables,
    explanation_violin_plot) {
  # Create output folder
  diem_plot_dir <- paste("./dIEM_plots", sep = "/")
  dir.create(diem_plot_dir)

  # Reduce patient_col_names to contain only the patient names
  if (sum(grepl("Zscore", patient_col_names)) > 0) {
    patient_col_names <- patient_col_names[-grep("Zscore", patient_col_names)]
  }

  patient_no_iem <- c()

  for (patient_id in patient_col_names) {
    # Select the top IEMs and filter on the IEM threshold
    patient_top_iems_probs <- diem_probability_score %>%
      select(c(Disease, !!sym(patient_id))) %>%
      arrange(desc(!!sym(patient_id))) %>%
      slice(1:iem_variables$top_number_iem_diseases) %>%
      filter(!!sym(patient_id) >= iem_variables$threshold_iem)

    if (nrow(patient_top_iems_probs) > 0) {
      list_metabolites_top_iems <- get_probabilities_top_iems(patient_top_iems_probs, expected_biomarkers_df, patient_id)

      # Get the Z-scores with metabolite information
      metabolites_iem_sorted <- merge_metabolite_info_zscores(list_metabolites_top_iems, zscore_patients_df)
      metabolites_iem_controls <- merge_metabolite_info_zscores(list_metabolites_top_iems, zscore_controls_df)

      # Get a list of dataframes for each IEM
      diem_metabolites_perpage <- get_data_per_metabolite_class(
        metabolites_iem_sorted,
        metabolites_iem_controls,
        nr_plots_perpage,
        number_of_samples$patients,
        number_of_samples$controls
      )
      # Get a dataframe of the top metabolites
      top_metabolites_patient <- prepare_toplist(
        patient_id,
        zscore_patients_df,
        number_of_metabolites$highest,
        number_of_metabolites$lowest
      )

      # Generate and save dIEM violin plots
      create_pdf_violin_plots(
        diem_plot_dir,
        patient_id,
        diem_metabolites_perpage,
        top_metabolites_patient,
        NULL,
        explanation_violin_plot
      )
    } else {
      patient_no_iem <- c(patient_no_iem, patient_id)
    }
  }
  return(patient_no_iem)
}

#' Get the IEM probabilities for a patient for all diseases
#'
#' @param patient_top_iems_probs: Dataframe containing the probability scores for diseases for a patient (matrix)
#' @param expected_biomarkers_df: Dataframe with information for HMDB codes about IEMs (matrix)
#' @param patient_id: Patient ID (string)
#'
#' @return list_metabolites_iems: Dataframes containing the HMDB codes and names for all diseases (list of matrices)
get_probabilities_top_iems <- function(patient_top_iems_probs, expected_biomarkers_df, patient_id) {
  # Get the metabolites for each IEM and their probability
  list_metabolites_iems <- list()
  metabolites_iems_names <- c()

  for (iem in patient_top_iems_probs$Disease) {
    # Get the IEM probabilities for the selected patient
    iem_probablity <- patient_top_iems_probs %>%
      filter(Disease == iem) %>%
      pull(!!sym(patient_id))
    metabolites_iems_names <- c(metabolites_iems_names, paste0(iem, ", probability score ", iem_probablity))
    # Get the HMDB codes and names for the IEM of the selected patient
    metabolites_iem_df <- expected_biomarkers_df %>%
      filter(Disease == iem) %>%
      select(HMDB_code, HMDB_name)
    # Add for each IEM the HMDB codes and names to a list
    list_metabolites_iems[[iem]] <- metabolites_iem_df
  }
  names(list_metabolites_iems) <- metabolites_iems_names

  return(list_metabolites_iems)
}

#' Save a list of patient IDs to a text file
#'
#' @param threshold_iem: IEM threshold (integer)
#' @param patient_no_iem: Patient IDs (vector of strings)
save_patient_no_iem <- function(threshold_iem, patient_no_iem) {
  patient_no_iem <- c(
    paste0(
      "The following patient(s) did not have dIEM probability scores higher than ",
      threshold_iem, " :"
    ),
    patient_no_iem
  )
  write(file = paste0("./missing_probability_scores.txt"), patient_no_iem)
}
