library(tidyverse)
library(terra)
library(geodata)
library(sf)

##### Load Raw Data ####
path <- getwd()
meta_data <- read.csv(paste0(path, "/LF_Meta_Data.csv"))


for(i in 1:nrow(meta_data)){
  assign(meta_data[i,"R_name"], 
         read.csv(paste0(path, meta_data[i, "path"])))
}

# Database # Primary Source # Confirmed (CO) / Suspected (SU) / Seroprevelance (SP) # Number of cases (for aggregates) # Sample Date (YYYY/MM/DD) # Sample Year # Primary Publication Year # Host Species # Hospital? # Country # State # Smallest Admin Unit # Coordinates  
# Need to add "Host_Type" = Rodent / Human
# Need to add "Years" with vector of all occurrence years
all_col <- c("Source", "Genus", "Species", "Latitude", "Longitude", "Ab", "Virus", "Region", "Village", "Country", "Presence", "Date", "Year_Start", "Year_End", "Database")


#### Load West Africa Vectors ####
admin_unit_access <- function(country_code) {
  x <- tryCatch(
    geodata::gadm(country = country_code, level = 3, path = tempdir()),
    error = function(e) NULL
  )
  
  if (is.null(x)) {
    message("Level 3 unavailable for ", country_code, " — falling back to level 2.")
    x <- tryCatch(
      geodata::gadm(country = country_code, level = 2, path = tempdir()),
      error = function(e) NULL
    )}
  x
}


country_codes <- c("CMR", "TCD", "CAF", "BEN", "BFA", "CIV", "GMB", "GHA", "GIN", "GNB", "LBR", "MLI", "MRT", "NER", "NGA", "SEN", "SLE", "TGO")

admin_list <- sapply(country_codes, admin_unit_access)

admin_vec <- vect(admin_list)
#plot(admin_vec)
#length(admin_vec)
#writeVector(admin_vec, "admin_vec.gpkg", overwrite = T)
#admin_vec <- vect("admin_vec.gpkg")


#### U of Idaho 1 ####
uidaho_c <- uidaho[, c("Source", "Genus", "Species", "Latitude", "Longitude", "NumPosAb",	"NumPosVirus", 
          "Town_Region",	"Village", "country_name")]

uidaho_c <- uidaho_c %>%
  mutate(
    Source = Source,
    Genus = Genus,
    Species = Species,
    Latitude = Latitude,
    Longitude = Longitude,
    Ab = NumPosAb,
    Virus = NumPosVirus,
    Region = Town_Region,
    Village = Village,
    Country = country_name,
    Presence = 1,
    Date = NA,
    Year_Start = NA,
    Year_End = NA,
    Database = "uidaho"
  ) %>%
  select(all_of(all_col))

uidaho_c["Ab"][uidaho_c["Ab"] == "None"] <- 0
uidaho_c["Virus"][uidaho_c["Virus"] == "None"] <- 0
uidaho_c <- uidaho_c[uidaho_c$Ab >= 1 | uidaho_c$Virus >= 1,]
uidaho_c[uidaho_c == "None"] <- NA
uidaho_c <- uidaho_c[(!is.na(uidaho_c$Latitude) & !is.na(uidaho_c$Longitude)) | (!is.na(uidaho_c$Country) & !is.na(uidaho_c$Village)), ]


#plot(admin_vec)
#points(uidaho_c$Longitude, uidaho_c$Latitude, col = "red")


#### U of Idaho 2 ####
uidaho_2c <- uidaho_2[, c("gbHost", "Latitude", "Longitude", "gbAccession",
                       "LocState",	"LocVillage", "country_name", "gbCollectYear")]

uidaho_2c <- uidaho_2c |>
  mutate(
    gbHost_clean = case_when(
      gbHost == "Human" ~ "Homo sapiens",
      gbHost == "Rodent" ~ NA_character_,
      TRUE ~ gsub("_", " ", trimws(gbHost))
    )
  ) |>
  separate_wider_delim(
    gbHost_clean,
    delim = " ",
    names = c("Genus", "Species"),
    too_few = "align_start",
    too_many = "merge"
  ) |>
  mutate(
    Species = na_if(Species, "sp.")
  )

uidaho_2c <- uidaho_2c %>%
  mutate(
    Source = gbAccession,
    Genus = Genus,
    Species = Species,
    Latitude = Latitude,
    Longitude = Longitude,
    Ab = 0,
    Virus = 1,
    Region = LocState,
    Village = LocVillage,
    Country = country_name,
    Presence = 1,
    Date = NA,
    Year_Start = gbCollectYear,
    Year_End = gbCollectYear,
    Database = "uidaho"
  ) %>%
  select(all_of(all_col))

uidaho_2c[uidaho_2c == "None"] <- NA
uidaho_2c <- uidaho_2c[uidaho_2c$Ab >= 1 | uidaho_2c$Virus >= 1,]
uidaho_2c <- uidaho_2c[(!is.na(uidaho_2c$Latitude) & !is.na(uidaho_2c$Longitude)) | (!is.na(uidaho_2c$Country) & !is.na(uidaho_2c$Village)), ]

#### Gibb 2017 ####
gibb_2017c <- gibb_2017[, c("Reference", "Rodent_or_human", "Latitude", "Longitude", "Number_acutecases", "Seroprevalence_percent",
                       "Admin_region",	"Town", "Country", "Year_start", "Year_end")]

# Need to add "Host_Type"
gibb_2017c <- gibb_2017c |>
  mutate(
    host_clean = trimws(Rodent_or_human),
    host_clean = na_if(host_clean, ""),
    host_clean = case_when(
      host_clean == "Human" ~ "Homo sapiens",
      sub("^([A-Za-z]+)\\.\\s+", "\\1", host_clean) == host_clean ~ host_clean,
      TRUE ~ sub("^M\\.\\s+", "Mastomys ", host_clean)
    )
  ) |>
  separate_wider_delim(
    host_clean,
    delim = " ",
    names = c("Genus", "Species"),
    too_few = "align_start",
    too_many = "merge"
  )

gibb_2017c <- gibb_2017c %>%
  mutate(
    Source = Reference,
    Genus = Genus,
    Species = Species,
    Latitude = Latitude,
    Longitude = Longitude,
    Ab = case_when(Seroprevalence_percent >= 0 ~ 1,
              .default = 0),
    Virus = Number_acutecases,
    Region = Admin_region,
    Village = Town,
    Country = Country,
    Presence = 1,
    Date = NA,
    Year_Start = Year_start,
    Year_End = Year_end,
    Database = "gibb_2017"
  ) %>%
  select(all_of(all_col))

gibb_2017c[gibb_2017c == "Not specified"] <- NA
gibb_2017c["Ab"][is.na(gibb_2017c["Ab"])] <- 0
gibb_2017c["Virus"][is.na(gibb_2017c["Virus"])] <- 0
gibb_2017c <- gibb_2017c[gibb_2017c$Ab >= 1 | gibb_2017c$Virus >= 1,]
gibb_2017c <- gibb_2017c[(!is.na(gibb_2017c$Latitude) & !is.na(gibb_2017c$Longitude)) | (!is.na(gibb_2017c$Country) & !is.na(gibb_2017c$Village)), ]

#### Klitting 2022 ####
klitting_2022c <- klitting_2022 %>%
  mutate(
    Source = Title,
    Genus = NA,
    Species = NA,
    Latitude = latitude,
    Longitude = longitude,
    Ab = 0,
    Virus = 1,
    Region = NA,
    Village = NA,
    Country = NA,
    Presence = 1,
    Date = NA,
    Year_Start = NA,
    Year_End = NA,
    Database = "klitting_2022"
  ) %>%
  select(all_of(all_col))

#### Basinski 2021 ####
basinski_2021c <- basinski_2021[, c("Lat", "Long", "gbHost", "gbCollectDate", "gbAccession",
                          "LocState",	"LocVillage", "Country", "gbCollectYear", "Reference")]
#All rodent
basinski_2021c <- basinski_2021c |>
  mutate(
    gbHost_clean = case_when(
      gbHost == "Human" ~ "Homo sapiens",
      gbHost == "Rodent" ~ NA_character_,
      TRUE ~ gsub("_", " ", trimws(gbHost))
    )
  ) |>
  separate_wider_delim(
    gbHost_clean,
    delim = " ",
    names = c("Genus", "Species"),
    too_few = "align_start",
    too_many = "merge"
  ) |>
  mutate(
    Species = na_if(Species, "sp.")
  )

basinski_2021c <- basinski_2021c %>%
  mutate(
    Source = case_when(is.na(Reference) ~ gbAccession,
                       .default = Reference),
    Genus = Genus,
    Species = Species,
    Latitude = Lat,
    Longitude = Long,
    Ab = 0,
    Virus = 1,
    Region = LocState,
    Village = LocVillage,
    Country = Country,
    Presence = 1,
    Date = gbCollectDate,
    Year_Start = gbCollectYear,
    Year_End = gbCollectYear,
    Database = "basinski_2021"
  ) %>%
  select(all_of(all_col))

basinski_2021c <- basinski_2021c[basinski_2021c$Ab >= 1 | basinski_2021c$Virus >= 1,]
basinski_2021c <- basinski_2021c[(!is.na(basinski_2021c$Latitude) & !is.na(basinski_2021c$Longitude)) | (!is.na(basinski_2021c$Country) & !is.na(basinski_2021c$Village)), ]

#### Basinksi 2021 - 2 ####
basinski_2021_2c <- basinski_2021_2[, c("Year", "Source", "Genus", "Species", "Latitude", "Longitude", "NumPosAb",	"NumPosVirus", 
                       "Town_Region",	"Village", "Country")]

basinski_2021_2c <- basinski_2021_2c |>
  mutate(year_clean = trimws(as.character(Year))) |>
  separate_wider_delim(
    year_clean,
    delim = "-",
    names = c("Year_Start", "Year_End"),
    too_few = "align_start",
    too_many = "merge"
  ) |>
  mutate(
    Year_End = if_else(is.na(Year_End) | Year_End == "", Year_Start, Year_End),
    Year_Start = as.integer(Year_Start),
    Year_End = as.integer(Year_End)
  )

basinski_2021_2c <- basinski_2021_2c %>%
  mutate(
    Source = Source,
    Genus = Genus,
    Species = Species,
    Latitude = Latitude,
    Longitude = Longitude,
    Ab = NumPosAb,
    Virus = NumPosVirus,
    Region = Town_Region,
    Village = Village,
    Country = Country,
    Presence = 1,
    Date = NA,
    Year_Start = Year_Start,
    Year_End = Year_End,
    Database = "basinski_2021"
  ) %>%
  select(all_of(all_col))

basinski_2021_2c["Ab"][is.na(basinski_2021_2c["Ab"])] <- 0
basinski_2021_2c["Virus"][is.na(basinski_2021_2c["Virus"])] <- 0
basinski_2021_2c <- basinski_2021_2c[basinski_2021_2c$Ab >= 1 | basinski_2021_2c$Virus >= 1,]
basinski_2021_2c <- basinski_2021_2c[(!is.na(basinski_2021_2c$Latitude) & !is.na(basinski_2021_2c$Longitude)) | (!is.na(basinski_2021_2c$Country) & !is.na(basinski_2021_2c$Village)), ]


#plot(admin_vec)
#points(basinski_2021_2c$Longitude, basinski_2021_2c$Latitude, col = "red")

#### Fichest-Calvet 2009 ####
fichet_2009c <- fichet_2009

parse_year_info <- function(x) {
  lapply(as.character(x), function(val) {
    if (is.na(val) || !nzchar(trimws(val))) {
      return(list(
        Year_Start = NA_integer_,
        Year_End   = NA_integer_,
        Years      = integer(0)
      ))
    }
    
    tokens <- unlist(strsplit(val, "\\s*,\\s*"))
    years <- integer()
    
    for (tok in tokens) {
      tok <- trimws(tok)
      parts <- unlist(strsplit(tok, "\\s*[–—-]\\s*"))
      
      start_yr <- suppressWarnings(as.integer(parts[1]))
      if (is.na(start_yr)) next
      
      if (length(parts) >= 2 && nzchar(parts[2])) {
        end_raw <- parts[2]
        end_yr <- suppressWarnings(as.integer(end_raw))
        
        # Expand 2-digit range ends like "74" -> 1974, "05" -> 2005
        if (!is.na(end_yr) && nchar(end_raw) <= 2) {
          century <- (start_yr %/% 100L) * 100L
          end_yr <- century + end_yr
          if (end_yr < start_yr) end_yr <- end_yr + 100L
        }
        
        if (!is.na(end_yr)) {
          years <- c(years, seq.int(from = start_yr, to = end_yr))
        } else {
          years <- c(years, start_yr)
        }
      } else {
        years <- c(years, start_yr)
      }
    }
    
    years <- sort(unique(years))
    
    if (length(years) == 0) {
      list(Year_Start = NA_integer_, Year_End = NA_integer_, Years = integer(0))
    } else {
      list(Year_Start = min(years), Year_End = max(years), Years = years)
    }
  })
}

parsed <- parse_year_info(fichet_2009c$Year)

fichet_2009c$Year_Start <- vapply(parsed, `[[`, integer(1), "Year_Start")
fichet_2009c$Year_End   <- vapply(parsed, `[[`, integer(1), "Year_End")
fichet_2009c$Years      <- lapply(parsed, `[[`, "Years")

fichet_2009c <- fichet_2009c %>%
  mutate(
    Source = paste(Human_Reference, Rodent_Reference),
    Genus = case_when(!is.na(Human_Reference) ~ "Homo",
                      .default = NA),
    Species = case_when(!is.na(Human_Reference) ~ "sapiens",
                        .default = NA),
    Latitude = Latitude,
    Longitude = Longitude,
    Ab = 0,
    Virus = 1,
    Region = Administrative.region,
    Village = Town.village.hospital,
    Country = Country,
    Presence = 1,
    Date = NA,
    Year_Start = Year_Start,
    Year_End = Year_End,
    Database = "fichet_2009"
  ) %>%
  select(all_of(all_col))

#### Bangura 2023 ####
bangura_2023c <- bangura_2023[,c("host", "Genus", "species",	"label", "country", "locality",	"latitude",	"longitude", "date", "reference")]

bangura_2023c <- bangura_2023c %>%
  mutate(
    Source = reference,
    Genus = Genus,
    Species = species,
    Latitude = latitude,
    Longitude = longitude,
    Ab = 0,
    Virus = 1,
    Region = NA,
    Village = locality,
    Country = country,
    Presence = 1,
    Date = case_when(is.na(date) ~ NA,
                     .default = as.Date(date, format = "%d-%b-%y")),
    Year_Start = case_when(is.na(date) ~ NA,,
                           .default = as.integer(format(Date, "%Y"))),
    Year_End = case_when(is.na(date) ~ NA,,
                         .default = as.integer(format(Date, "%Y"))),
    Database = "bangura_2023"
  ) %>%
  select(all_of(all_col))

bangura_2023c <- bangura_2023c[bangura_2023c$Ab >= 1 | bangura_2023c$Virus >= 1,]
bangura_2023c <- bangura_2023c[(!is.na(bangura_2023c$Latitude) & !is.na(bangura_2023c$Longitude)) | (!is.na(bangura_2023c$Country) & !is.na(bangura_2023c$Village)), ]


#### Marien 2020 ####
# replace "this study" with "Marien 2020"



#### Safronetz 2013 ####
safronetz_2013c <- safronetz_2013

parse_last_date <- function(x) {
  cleaned <- trimws(as.character(x))
  cleaned <- gsub("[–—]", "-", cleaned)
  cleaned <- gsub("\\s+", "-", cleaned)
  # If a day range is present (e.g. "5-6-Oct-11" or "8-9-June-09"), keep the final day
  cleaned <- sub("^\\d+-(\\d+-[A-Za-z]+-\\d{2})$", "\\1", cleaned)
  # Normalize full month names like "June" -> "Jun" so %b matches reliably
  cleaned <- sub("-June-", "-Jun-", cleaned, ignore.case = TRUE)
  
  as.Date(cleaned, format = "%d-%b-%y")
}

safronetz_2013c$Date <- parse_last_date(safronetz_2013c$Dates)

safronetz_2013c <- safronetz_2013c %>%
  mutate(
    Source = "safronetz_2013",
    Genus = "Mastomys",
    Species = "natalensis",
    Latitude = NA,
    Longitude = NA,
    Ab = Serological_results,
    Virus = RT_PCR_results,
    Region = NA,
    Village = Village,
    Country = Country,
    Presence = 1,
    Date = Date,
    Year_Start = Year,
    Year_End = Year,
    Database = "safronetz_2013"
  ) %>%
  select(all_of(all_col))

safronetz_2013c <- safronetz_2013c[safronetz_2013c$Ab >= 1 | safronetz_2013c$Virus >= 1,]
safronetz_2013c <- safronetz_2013c[(!is.na(safronetz_2013c$Latitude) & !is.na(safronetz_2013c$Longitude)) | (!is.na(safronetz_2013c$Country) & !is.na(safronetz_2013c$Village)), ]


