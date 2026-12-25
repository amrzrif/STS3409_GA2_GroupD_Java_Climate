# 1. Auto-locate downloaded Giovanni CSV files (supports flat folder or repo layout)
find_nasa_file <- function(keyword) {
  search_dirs <- c("data/raw", "../data/raw", ".")
  for (d in search_dirs) {
    if (dir.exists(d)) {
      files <- list.files(
        path = d,
        pattern = paste0(keyword, ".*\\.csv$"),
        ignore.case = TRUE,
        full.names = TRUE
      )
      if (length(files) > 0) {
        cat("Matched file:", files[1], "\n")
        return(files[1])
      }
    }
  }
  cat("Current working directory:", getwd(), "\n")
  cat("Files found in directory:\n")
  print(list.files())
  stop(paste("Cannot find CSV containing:", keyword, "- Please check folder and working directory!"))
}

# 2. Parse Giovanni CSV: skip metadata headers and convert NASA fill values (-9999) to NA
read_giovanni_csv <- function(keyword, col_name) {
  filepath <- find_nasa_file(keyword)
  lines <- readLines(filepath, warn = FALSE)
  
  first_data_row <- grep('^"?[0-9]{4}-[0-9]{2}-[0-9]{2}', lines)[1]
  if (is.na(first_data_row)) {
    stop(paste("Could not locate YYYY-MM-DD date rows in:", filepath))
  }
  
  df <- read.csv(
    filepath,
    skip = first_data_row - 1,
    header = FALSE,
    stringsAsFactors = FALSE
  )
  
  df <- df[, 1:2]
  names(df) <- c("date", col_name)
  df$date <- as.Date(substr(trimws(df$date), 1, 10))
  df[[col_name]] <- suppressWarnings(as.numeric(df[[col_name]]))
  df[[col_name]][df[[col_name]] <= -999] <- NA
  
  return(df)
}

# 3. Read the 3 raw NASA GLDAS v2.0 variables
sw_df   <- read_giovanni_csv("SWdown_f_tavg", "sw_rad_wm2")
evap_df <- read_giovanni_csv("Evap_tavg",     "evap_raw")
qair_df <- read_giovanni_csv("Qair_f_tavg",   "qair_raw")

# 4. Merge by date and sort chronologically
climate_df <- merge(sw_df, evap_df, by = "date")
climate_df <- merge(climate_df, qair_df, by = "date")
climate_df <- climate_df[order(climate_df$date), ]

# 5. Remove any rows with missing values
climate_df <- na.omit(climate_df)

# 6. Physical unit conversions (improves numerical stability for MLE optim/Hessian)
climate_df$evap_mm_day <- climate_df$evap_raw * 86400  # kg m-2 s-1 -> mm/day
climate_df$qair_g_kg   <- climate_df$qair_raw * 1000   # kg kg-1    -> g/kg

# 7. Add temporal tags & Java Island monsoon seasons (Southern Hemisphere climatology)
climate_df$year  <- as.numeric(format(climate_df$date, "%Y"))
climate_df$month <- as.numeric(format(climate_df$date, "%m"))
climate_df$season <- ifelse(
  climate_df$month %in% c(11, 12, 1, 2, 3), "Wet Season (NW Monsoon)",
  ifelse(climate_df$month %in% c(5, 6, 7, 8, 9), "Dry Season (SE Monsoon)", "Transition")
)

# 8. Export final cleaned dataset (auto-saves into data/ if present)
final_df <- climate_df[, c("date", "year", "month", "season", "sw_rad_wm2", "evap_mm_day", "qair_g_kg")]
output_path <- if (dir.exists("data")) {
  "data/indonesia_java_climate_1964_2014.csv"
} else if (dir.exists("../data")) {
  "../data/indonesia_java_climate_1964_2014.csv"
} else {
  "indonesia_java_climate_1964_2014.csv"
}
write.csv(final_df, output_path, row.names = FALSE)

# 9. Compliance, numerical safety & correlation verification
cat("\n========== JAVA ISLAND DATA CLEANING COMPLETE ==========\n")
cat("Saved to:", normalizePath(output_path, mustWork = FALSE), "\n")
cat("Total valid rows (Required >= 18250):", nrow(final_df), "\n")
cat("Date range:", as.character(min(final_df$date)), "to", as.character(max(final_df$date)), "\n")
cat("Missing values (NA):", sum(is.na(final_df)), "\n")
cat("Non-positive days -> SW_rad:", sum(final_df$sw_rad_wm2 <= 0),
    "| Evap:", sum(final_df$evap_mm_day <= 0),
    "| Qair:", sum(final_df$qair_g_kg <= 0), "\n\n")

cat("--- Summary Statistics ---\n")
print(summary(final_df[, c("sw_rad_wm2", "evap_mm_day", "qair_g_kg")]))

cat("\n--- Pearson Correlation Matrix ---\n")
print(round(cor(final_df[, c("sw_rad_wm2", "evap_mm_day", "qair_g_kg")]), 3))
