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
# Need to add "Host_Type"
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
    Database = "uidaho_2"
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
klitting_2022c <- klitting_2022