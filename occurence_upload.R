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

# Extra columns pulled out of every source to support duplicate detection (see "Deduplicate" section at the end).
# The first two are the "Host_Type" and "Years" items from the to-do notes above.
#   Host_Type : "Human" / "Rodent" / "Both" (NA = unknown)
#   Years     : every occurrence year, ";"-delimited, e.g. "1990;1991;1992"
#   Accession : GenBank accession(s), ";"-delimited (sequence datasets only)
#   Ref_Key   : ";"-delimited provenance tokens used to tell when one dataset is pulling from another:
#               "doi:<doi>", "pmid:<id>", "ref:<first author>_<year>" and "src:genbank" (row is a GenBank sequence)
extra_col <- c("Host_Type", "Years", "Accession", "Ref_Key")

#### Helpers for the extra columns ####
# "Human" if the host is Homo / human, "Rodent" for any other named host (incl. a bare "Rodent"), NA if unknown
host_type <- function(genus = NA, host = NA) {
  host  <- na_if(tolower(trimws(as.character(host))), "")   # read.csv leaves blank cells as "", not NA
  genus <- na_if(trimws(as.character(genus)), "")
  case_when(
    genus %in% "Homo" | host %in% c("human", "homo sapiens") ~ "Human",
    !is.na(genus) | !is.na(host) ~ "Rodent",
    .default = NA_character_
  )
}

# "1990;1991;1992" from a start and an end year (NA if either is unusable or the span is implausibly long)
year_seq <- function(start, end) {
  s <- suppressWarnings(as.integer(start))
  e <- suppressWarnings(as.integer(end))
  e <- ifelse(is.na(e), s, e)
  s <- ifelse(is.na(s), e, s)
  vapply(seq_along(s), function(i) {
    if (is.na(s[i]) || is.na(e[i]) || e[i] < s[i] || e[i] - s[i] > 80) NA_character_
    else paste(s[i]:e[i], collapse = ";")
  }, character(1))
}

# Provenance tokens from a free-text citation ("Andersen et al. 2015", "Fraser_Campbell_1974",
# "Olschlager et al. 2010, Fichet-Calvet et al. 2016"), a DOI, a PubMed ID and/or a fixed extra token.
# "this study" is replaced by `self` (e.g. "bangura_2023").
ref_keys <- function(ref = NA, doi = NA, pmid = NA, self = NA, extra = NA) {
  n <- max(length(ref), length(doi), length(pmid), length(extra))
  ref   <- rep_len(as.character(ref), n)
  doi   <- rep_len(as.character(doi), n)
  pmid  <- rep_len(as.character(pmid), n)
  extra <- rep_len(as.character(extra), n)
  vapply(seq_len(n), function(i) {
    tok <- character()
    if (!is.na(ref[i])) {
      if (!is.na(self) && grepl("this study", ref[i], ignore.case = TRUE)) tok <- c(tok, paste0("ref:", self))
      parts <- unlist(strsplit(ref[i], ";|(?<=[0-9]{4}|[0-9]{4}[a-z]),\\s+(?=[A-Z])", perl = TRUE))
      for (p in stringi::stri_trans_general(trimws(parts), "Latin-ASCII")) {
        au <- regmatches(p, regexpr("^[A-Za-z][A-Za-z'-]+", p))
        yr <- regmatches(p, regexpr("(19|20)[0-9]{2}", p))
        if (length(au) == 1 && length(yr) == 1) {
          tok <- c(tok, paste0("ref:", tolower(gsub("[^A-Za-z]", "", au)), "_", yr))
        }
      }
    }
    if (!is.na(doi[i])) {
      d <- tolower(trimws(unlist(strsplit(doi[i], "[;[:space:]]+"))))
      d <- sub("^https?://(dx\\.)?doi\\.org/", "", d)
      d <- d[grepl("^10\\.", d)]   # real DOIs only (some rows hold "none" / "NA")
      if (length(d)) tok <- c(tok, paste0("doi:", d))
    }
    pm <- suppressWarnings(as.numeric(pmid[i]))
    if (!is.na(pm)) tok <- c(tok, paste0("pmid:", sprintf("%.0f", pm)))
    if (!is.na(extra[i])) tok <- c(tok, extra[i])
    if (length(tok)) paste(unique(tok), collapse = ";") else NA_character_
  }, character(1))
}

# PubMed ID from a pubmed URL (NA for other kinds of link)
pubmed_id <- function(url) {
  ifelse(grepl("pubmed/[0-9]+", url), sub(".*pubmed/([0-9]+).*", "\\1", url), NA_character_)
}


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
                       "Town_Region",	"Village", "country_name", "DOI")]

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
    Database = "uidaho",
    Host_Type = host_type(Genus),
    Years = NA_character_,
    Accession = NA_character_,
    Ref_Key = ref_keys(Source, doi = DOI)
  ) %>%
  select(all_of(c(all_col, extra_col)))

uidaho_c["Ab"][uidaho_c["Ab"] == "None"] <- 0
uidaho_c["Virus"][uidaho_c["Virus"] == "None"] <- 0
uidaho_c <- uidaho_c[uidaho_c$Ab >= 1 | uidaho_c$Virus >= 1,]
uidaho_c[uidaho_c == "None"] <- NA
uidaho_c <- uidaho_c[(!is.na(uidaho_c$Latitude) & !is.na(uidaho_c$Longitude)) | (!is.na(uidaho_c$Country) & !is.na(uidaho_c$Village)), ]


#plot(admin_vec)
#points(uidaho_c$Longitude, uidaho_c$Latitude, col = "red")


#### U of Idaho 2 ####
uidaho_2c <- uidaho_2[, c("gbHost", "Latitude", "Longitude", "gbAccession",
                          "LocState",	"LocVillage", "country_name", "gbCollectYear",
                          "Reference", "gbPubMedID")]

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
    Database = "uidaho",
    Host_Type = host_type(Genus, gbHost),
    Years = year_seq(gbCollectYear, gbCollectYear),
    Accession = gbAccession,
    Ref_Key = ref_keys(Reference, pmid = gbPubMedID, extra = "src:genbank")
  ) %>%
  select(all_of(c(all_col, extra_col)))

uidaho_2c[uidaho_2c == "None"] <- NA
uidaho_2c <- uidaho_2c[uidaho_2c$Ab >= 1 | uidaho_2c$Virus >= 1,]
uidaho_2c <- uidaho_2c[(!is.na(uidaho_2c$Latitude) & !is.na(uidaho_2c$Longitude)) | (!is.na(uidaho_2c$Country) & !is.na(uidaho_2c$Village)), ]

#### Gibb 2017 ####
gibb_2017c <- gibb_2017[, c("Reference", "Rodent_or_human", "Latitude", "Longitude", "Number_acutecases", "Seroprevalence_percent",
                            "Admin_region",	"Town", "Country", "Year_start", "Year_end", "Reference_url")]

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
    Database = "gibb_2017",
    Host_Type = host_type(Genus, Rodent_or_human),
    Years = year_seq(Year_start, Year_end),
    Accession = NA_character_,
    Ref_Key = ref_keys(Reference, pmid = pubmed_id(Reference_url))
  ) %>%
  select(all_of(c(all_col, extra_col)))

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
    Database = "klitting_2022",
    # source = "Litterature" rows cite Fichet-Calvet & Rogers 2009 (Title/DOI); "sequence_db" rows are GenBank-derived
    Host_Type = NA_character_,
    Years = NA_character_,
    Accession = NA_character_,
    Ref_Key = ref_keys(doi = DOI, pmid = PMID, extra = if_else(source == "sequence_db", "src:genbank", NA_character_))
  ) %>%
  select(all_of(c(all_col, extra_col)))

#### Basinski 2021 ####
basinski_2021c <- basinski_2021[, c("Lat", "Long", "gbHost", "gbCollectDate", "gbAccession",
                                    "LocState",	"LocVillage", "Country", "gbCollectYear", "Reference", "gbPubMedID")]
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

parse_full_dmy_short <- function(x) {
  x <- trimws(as.character(x))
  # Keep only strings with day-month-2digit-year (rejects "2009" and "12-Mar")
  is_full <- grepl("^\\d{1,2}-[A-Za-z]{3,}-\\d{2}$", x)
  out <- rep(as.Date(NA), length(x))
  
  if (any(is_full)) {
    old_locale <- Sys.getlocale("LC_TIME")
    on.exit(Sys.setlocale("LC_TIME", old_locale), add = TRUE)
    suppressWarnings(Sys.setlocale("LC_TIME", "C"))
    out[is_full] <- as.Date(x[is_full], format = "%d-%b-%y")
  }
  out
}

basinski_2021c$gbCollectDate <- parse_full_dmy_short(basinski_2021c$gbCollectDate)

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
    Database = "basinski_2021",
    Host_Type = host_type(Genus, gbHost),
    Years = year_seq(gbCollectYear, gbCollectYear),
    Accession = gbAccession,
    Ref_Key = ref_keys(Reference, pmid = gbPubMedID, extra = "src:genbank")
  ) %>%
  select(all_of(c(all_col, extra_col)))

basinski_2021c <- basinski_2021c[basinski_2021c$Ab >= 1 | basinski_2021c$Virus >= 1,]
basinski_2021c <- basinski_2021c[(!is.na(basinski_2021c$Latitude) & !is.na(basinski_2021c$Longitude)) | (!is.na(basinski_2021c$Country) & !is.na(basinski_2021c$Village)), ]

#### Basinksi 2021 - 2 ####
basinski_2021_2c <- basinski_2021_2[, c("Year", "Source", "Genus", "Species", "Latitude", "Longitude", "NumPosAb",	"NumPosVirus", 
                                        "Town_Region",	"Village", "Country", "DOI")]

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
    Database = "basinski_2021",
    Host_Type = host_type(Genus),
    Years = year_seq(Year_Start, Year_End),
    Accession = NA_character_,
    Ref_Key = ref_keys(Source, doi = DOI)
  ) %>%
  select(all_of(c(all_col, extra_col)))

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
    # read.csv leaves blank cells as "" (not NA), so test for non-blank rather than !is.na()
    has_human  = nzchar(trimws(Human_Reference)) & !is.na(Human_Reference),
    has_rodent = nzchar(trimws(Rodent_Reference)) & !is.na(Rodent_Reference),
    Source = paste(Human_Reference, Rodent_Reference),
    Genus = case_when(has_human ~ "Homo",
                      .default = NA),
    Species = case_when(has_human ~ "sapiens",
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
    Database = "fichet_2009",
    Host_Type = case_when(has_human & has_rodent ~ "Both",
                          has_human ~ "Human",
                          has_rodent ~ "Rodent",
                          .default = NA_character_),
    Years = vapply(Years, function(y) if (length(y)) paste(y, collapse = ";") else NA_character_, character(1)),
    Accession = NA_character_,
    # every row of this table comes from Fichet-Calvet & Rogers 2009 (PLoS NTD 3:e388); Klitting 2022 cites it by Title/DOI
    Ref_Key = "doi:10.1371/journal.pntd.0000388;pmid:19255625;ref:fichetcalvet_2009"
  ) %>%
  select(all_of(c(all_col, extra_col)))

#### Bangura 2023 ####
bangura_2023c <- bangura_2023[,c("host", "Genus", "species",	"label", "country", "locality",	"latitude",	"longitude", "date", "reference")]
bangura_2023c$Accession <- bangura_2023[[1]]   # first column ("N°") is the GenBank accession
# the supplement repeats some accession numbers across unrelated samples (different villages, hosts and years),
# so only accessions that occur once in the table can identify a record
bangura_2023c$Accession[duplicated(bangura_2023c$Accession) | duplicated(bangura_2023c$Accession, fromLast = TRUE)] <- NA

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
    Database = "bangura_2023",
    Host_Type = host_type(Genus, host),
    Years = year_seq(Year_Start, Year_End),
    Accession = Accession,
    Ref_Key = ref_keys(reference, self = "bangura_2023", extra = "src:genbank")
  ) %>%
  select(all_of(c(all_col, extra_col)))

bangura_2023c <- bangura_2023c[bangura_2023c$Ab >= 1 | bangura_2023c$Virus >= 1,]
bangura_2023c <- bangura_2023c[(!is.na(bangura_2023c$Latitude) & !is.na(bangura_2023c$Longitude)) | (!is.na(bangura_2023c$Country) & !is.na(bangura_2023c$Village)), ]


#### Marien 2020 ####
# replace "this study" with "Marien 2020"
marien_2020c <- marien_2020

# GenBank accessions are in the "N° GP" and "N° NP" columns (read in as N..GP / N..NP)
acc_cols <- grep("^N.*(GP|NP)$", names(marien_2020c), value = TRUE)
marien_2020c$Accession <- apply(marien_2020c[acc_cols], 1, function(x) {
  x <- trimws(x[!is.na(x)])
  x <- x[nzchar(x)]
  if (length(x)) paste(x, collapse = ";") else NA_character_
})

marien_2020c <- marien_2020c %>%
  mutate(
    Source = case_when(reference == "this study" ~ "marien_2020",
                       .default = reference),
    Genus = NA,
    Species = NA,
    Latitude = NA,
    Longitude = NA,
    Ab = 0,
    Virus = 1,
    Region = NA,
    Village = locality,
    Country = country,
    Presence = 1,
    Date = if_else(
      is.na(date) | !nzchar(trimws(as.character(date))),
      as.Date(NA),
      as.Date(sub("\\.(\\d{2})$", ".20\\1", trimws(as.character(date))), format = "%d.%m.%Y")
    ),
    # two-digit years were all read as 20xx (e.g. 81 -> 2081); a date in the future must be 19xx
    Date = if_else(!is.na(Date) & Date > Sys.Date(), Date %m-% years(100), Date),
    Year_Start = as.integer(format(Date, "%Y")),
    Year_End = as.integer(format(Date, "%Y")),
    Database = "marien_2020",
    Host_Type = NA_character_,   # table gives the virus lineage, not the host
    Years = year_seq(Year_Start, Year_End),
    Accession = Accession,
    Ref_Key = ref_keys(reference, self = "marien_2020", extra = "src:genbank")
  ) %>%
  select(all_of(c(all_col, extra_col)))

marien_2020c <- marien_2020c |>
  mutate(across(
    where(is.character),
    ~ na_if(trimws(.x), "")
  ))
marien_2020c <- marien_2020c[(!is.na(marien_2020c$Latitude) & !is.na(marien_2020c$Longitude)) | (!is.na(marien_2020c$Country) & !is.na(marien_2020c$Village)), ]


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
    Database = "safronetz_2013",
    Host_Type = "Rodent",
    Years = year_seq(Year, Year),
    Accession = NA_character_,
    Ref_Key = "ref:safronetz_2013"
  ) %>%
  select(all_of(c(all_col, extra_col)))

safronetz_2013c <- safronetz_2013c[safronetz_2013c$Ab >= 1 | safronetz_2013c$Virus >= 1,]
safronetz_2013c <- safronetz_2013c[(!is.na(safronetz_2013c$Latitude) & !is.na(safronetz_2013c$Longitude)) | (!is.na(safronetz_2013c$Country) & !is.na(safronetz_2013c$Village)), ]


#### Combine Dataframes ####

correct_types <- function(df){df %>% mutate(
  Source = as.factor(Source),
  Genus = as.factor(Genus),
  Species = as.factor(Species),
  Latitude = as.double(Latitude),
  Longitude = as.double(Longitude),
  Ab = as.integer(Ab),
  Virus = as.integer(Virus),
  Region = as.character(Region),
  Village = as.character(Village),
  Country = as.factor(Country),
  Presence = as.integer(Presence),
  Date = Date,
  Year_Start = as.integer(Year_Start),
  Year_End = as.integer(Year_End),
  Database = as.factor(Database),
  Host_Type = as.character(Host_Type),
  Years = as.character(Years),
  Accession = as.character(Accession),
  Ref_Key = as.character(Ref_Key)
)}

df_list <- list(uidaho_c, uidaho_2c, gibb_2017c, klitting_2022c, basinski_2021c, 
                basinski_2021_2c, fichet_2009c, bangura_2023c, marien_2020c, safronetz_2013c)

df_list <- lapply(df_list, correct_types)

combined_df <- bind_rows(df_list)

str(combined_df)

# Same file as before the extra columns were added (all_col only); the full table with extra_col is deduplicated below
write.csv(combined_df, "combined_df.csv")


#### Deduplicate ####
# Different datasets re-use each other's records (and many sequence rows come from the same sample), so the same
# occurrence can appear several times in combined_df. Records are duplicates when:
#   1. Same GenBank accession                                         -> always duplicates (checked first, then condensed)
#   2. Both rows have coordinates: same coordinates (within coord_tol), same year and a compatible host
#   3. Either row lacks coordinates: same village + country, same year and a compatible host
# "Compatible host" : Host_Type, Genus and Species are each equal OR missing in at least one of the two rows
#                     (Host_Type "Both" matches Human and Rodent).
# "Same year"       : the two rows share at least one year in Years. A row with no year matches a row with a year only
#                     if their sources are linked (shared DOI / PubMed ID / author-year reference in Ref_Key, or both
#                     are GenBank sequences); two rows that both lack a year match each other.
# Rows are grouped greedily (most complete rows first) and a row only joins a group if it matches EVERY row already in
# it, so a row with a missing field can be absorbed into a group but can never chain two different groups together.

## ---- Settings ----
coord_tol   <- 0.01    # degrees (~1 km): coordinates closer than this in both latitude and longitude count as "the same"
# (sources round to 2 decimals or geocode the same village differently); 0 = exactly equal only
db_priority <- c("uidaho", "basinski_2021", "bangura_2023", "marien_2020", "safronetz_2013",
                 "gibb_2017", "fichet_2009", "klitting_2022")   # when merged rows disagree, earlier databases win
count_fun   <- max     # how Ab / Virus counts are combined across merged rows (max = no double counting; sum = add up)
sep_list    <- " | "   # separator for the merged Source / Database lists

## ---- Helpers ----
# lower-case ASCII letters/digits only, for comparing spellings ("Cote d'Ivoire" == "Côte d’Ivoire")
std_text <- function(x) {
  x <- gsub("[^a-z0-9]", "", tolower(stringi::stri_trans_general(as.character(x), "Latin-ASCII")))
  x[!nzchar(x)] <- NA_character_
  x
}

std_country <- function(x) {
  key <- std_text(x)
  out <- trimws(as.character(x))
  out[grepl("^cote.*ivoire$|^ivorycoast$", key)] <- "Cote d'Ivoire"
  out[grepl("^burkina", key)] <- "Burkina Faso"
  out[!nzchar(out)] <- NA_character_
  out
}

# n x n logical matrix: TRUE where two rows share at least one ";"-delimited token
token_link <- function(x) {
  n   <- length(x)
  tok <- strsplit(x, ";", fixed = TRUE)
  long <- tibble(row = rep(seq_len(n), lengths(tok)), tok = unlist(tok)) %>%
    filter(!is.na(tok), nzchar(tok))
  M <- matrix(FALSE, n, n)
  if (nrow(long) > 0) {
    pairs <- inner_join(long, long, by = "tok", relationship = "many-to-many")
    M[cbind(pairs$row.x, pairs$row.y)] <- TRUE
  }
  M
}

# group id (1..k) for each of n items, given pairs (a[i], b[i]) that belong together
connected_components <- function(n, a, b) {
  parent <- seq_len(n)
  find <- function(x) {
    while (parent[x] != x) {
      parent[x] <<- parent[parent[x]]
      x <- parent[x]
    }
    x
  }
  for (k in seq_along(a)) {
    ra <- find(a[k]); rb <- find(b[k])
    if (ra != rb) parent[max(ra, rb)] <- min(ra, rb)
  }
  root <- vapply(seq_len(n), find, integer(1))
  match(root, unique(root))
}

same_value  <- function(v) { m <- outer(v, v, "=="); m[is.na(m)] <- FALSE; m }
na_or_same  <- function(v) same_value(v) | outer(is.na(v), is.na(v), "|")
within_tol  <- function(v, tol) { d <- abs(outer(v, v, "-")); !is.na(d) & d <= tol + 1e-9 }

first_non_na <- function(x) x[!is.na(x)][1]
min_na <- function(x) if (all(is.na(x))) x[NA_integer_] else min(x, na.rm = TRUE)
max_na <- function(x) if (all(is.na(x))) x[NA_integer_] else max(x, na.rm = TRUE)
union_list <- function(x, sep = sep_list) {
  t <- unique(unlist(strsplit(x[!is.na(x)], sep, fixed = TRUE)))
  t <- t[nzchar(t)]
  if (length(t)) paste(t, collapse = sep) else NA_character_
}
union_tokens <- function(x) {
  t <- unique(unlist(strsplit(x[!is.na(x)], ";", fixed = TRUE)))
  t <- t[nzchar(t)]
  if (length(t)) paste(sort(t), collapse = ";") else NA_character_
}
union_years <- function(x) {
  y <- sort(unique(suppressWarnings(as.integer(unlist(strsplit(x[!is.na(x)], ";", fixed = TRUE))))))
  if (length(y)) paste(y, collapse = ";") else NA_character_
}
merge_host <- function(x) {
  x <- unique(x[!is.na(x)])
  if (length(x) == 0) NA_character_ else if (length(x) == 1) x else "Both"
}

# One row per group. Within a group the row from the highest-priority database supplies Genus, Species, coordinates,
# Region, Village and Country (first non-missing value); years are the span of all rows; Ab / Virus use count_fun.
condense <- function(df, group) {
  df %>%
    mutate(.grp = group) %>%
    arrange(.grp, .prio, row_min) %>%
    group_by(.grp) %>%
    summarise(
      Source     = union_list(Source),
      Genus      = first_non_na(Genus),
      Species    = first_non_na(Species),
      .xy        = which(!is.na(Latitude) & !is.na(Longitude))[1],
      Longitude  = Longitude[.xy],
      Latitude   = Latitude[.xy],
      lat_range  = if (all(is.na(Latitude))) NA_real_ else diff(range(Latitude, na.rm = TRUE)),
      lon_range  = if (all(is.na(Longitude))) NA_real_ else diff(range(Longitude, na.rm = TRUE)),
      Ab         = if (all(is.na(Ab))) NA_integer_ else as.integer(count_fun(Ab, na.rm = TRUE)),
      Virus      = if (all(is.na(Virus))) NA_integer_ else as.integer(count_fun(Virus, na.rm = TRUE)),
      Region     = first_non_na(Region),
      Village    = first_non_na(Village),
      Country    = first_non_na(Country),
      Presence   = as.integer(max(Presence, na.rm = TRUE)),
      Date       = min_na(Date),
      Year_Start = min_na(Year_Start),
      Year_End   = max_na(Year_End),
      Database   = union_list(Database),
      Host_Type  = merge_host(Host_Type),
      Years      = union_years(Years),
      Accession  = union_tokens(Accession),
      Ref_Key    = union_tokens(Ref_Key),
      N_Records  = sum(N_Records),
      .prio      = min(.prio),
      row_min    = min(row_min),
      .groups    = "drop"
    ) %>%
    select(-.xy)
}

## ---- Prepare ----
dd <- combined_df %>%
  mutate(
    row_id = row_number(),
    across(c(Source, Genus, Species, Country, Database), as.character),
    Country   = std_country(Country),
    Years     = coalesce(Years, year_seq(Year_Start, Year_End)),   # safety net: build Years from Year_Start/Year_End
    # accession without version suffix, upper case ("af182247.1" and "AF182247" are the same record)
    Accession = vapply(strsplit(Accession, ";", fixed = TRUE), function(a) {
      a <- toupper(sub("\\.[0-9]+$", "", trimws(a)))
      a <- unique(a[!is.na(a) & nzchar(a)])
      if (length(a)) paste(a, collapse = ";") else NA_character_
    }, character(1)),
    N_Records = 1L,
    .prio     = coalesce(match(Database, db_priority), length(db_priority) + 1L),
    row_min   = row_id
  )

## ---- Step 1: rows sharing a GenBank accession are the same record ----
acc_link <- token_link(dd$Accession)
acc_pairs <- which(acc_link & upper.tri(acc_link), arr.ind = TRUE)
dd$unit <- connected_components(nrow(dd), acc_pairs[, 1], acc_pairs[, 2])
U <- condense(dd, dd$unit)                    # one row per accession-unit (rows without an accession stay alone)
rm(acc_link)

## ---- Step 2: coordinates / village + year + host ----
n <- nrow(U)
U <- U %>%
  mutate(
    Village_key = std_text(Village),
    Country_key = std_text(Country),
    has_xy      = !is.na(Latitude) & !is.na(Longitude),
    host_m      = if_else(Host_Type %in% "Both", NA_character_, Host_Type),
    genus_m     = if_else(Host_Type %in% "Both", NA_character_, Genus),
    species_m   = if_else(Host_Type %in% "Both", NA_character_, Species)
  )

# host
host_ok <- na_or_same(U$host_m) & na_or_same(U$genus_m) & na_or_same(U$species_m)

# year
yr_list   <- lapply(strsplit(U$Years, ";", fixed = TRUE), function(y) suppressWarnings(as.integer(y)))
yr_levels <- sort(unique(unlist(yr_list)))
Ymat <- matrix(0, n, length(yr_levels))
for (i in seq_len(n)) {
  idx <- match(yr_list[[i]], yr_levels)
  idx <- idx[!is.na(idx)]
  if (length(idx)) Ymat[i, idx] <- 1
}
share_year <- (Ymat %*% t(Ymat)) > 0
yr_na      <- rowSums(Ymat) == 0
linked     <- token_link(U$Ref_Key)           # same publication (DOI / PMID / author-year) or both GenBank sequences
year_ok    <- share_year |
  outer(yr_na, yr_na, "&") |
  (outer(yr_na, yr_na, "xor") & linked)
rm(Ymat, share_year, linked)

# location
both_xy      <- outer(U$has_xy, U$has_xy, "&")
xy_near      <- within_tol(U$Latitude, coord_tol) & within_tol(U$Longitude, coord_tol)
village_same <- same_value(U$Village_key) & same_value(U$Country_key)
loc_ok       <- (both_xy & xy_near) | (!both_xy & village_same)

M <- host_ok & year_ok & loc_ok
diag(M) <- TRUE

# greedy grouping, most complete rows first (complete linkage: a row joins a group only if it matches all members)
info <- 4 * !is.na(U$Years) + 2 * !is.na(U$Genus) + !is.na(U$Species) + U$has_xy
ord  <- order(-info, U$.prio, U$row_min)
grp  <- integer(n)
members <- list()
n_ambiguous <- 0L   # rows that fitted more than one existing group (they join the first, most complete one)
for (i in ord) {
  cand <- sort(unique(grp[M[i, ] & grp > 0]))
  fits <- cand[vapply(cand, function(g) all(M[i, members[[g]]]), logical(1))]
  if (length(fits) > 1) n_ambiguous <- n_ambiguous + 1L
  joined <- FALSE
  if (length(fits) > 0) {
    g <- fits[1]
    grp[i] <- g
    members[[g]] <- c(members[[g]], i)
    joined <- TRUE
  }
  if (!joined) {
    members[[length(members) + 1]] <- i
    grp[i] <- length(members)
  }
}
U$Dup_ID <- grp

## ---- Diagnostics ----
# same village, country, year and host but coordinates differ by more than coord_tol: possible duplicates to review
near_miss <- which(both_xy & !xy_near & village_same & host_ok & year_ok & outer(grp, grp, "!=") & upper.tri(M), arr.ind = TRUE)
near_miss <- tibble(
  a = U$Village[near_miss[, 1]], b = U$Village[near_miss[, 2]], Country = U$Country[near_miss[, 1]],
  Years_a = U$Years[near_miss[, 1]], Years_b = U$Years[near_miss[, 2]],
  lat_a = U$Latitude[near_miss[, 1]], lon_a = U$Longitude[near_miss[, 1]],
  lat_b = U$Latitude[near_miss[, 2]], lon_b = U$Longitude[near_miss[, 2]]
)

# rows merged by accession whose coordinates disagree by more than coord_tol
acc_coord_conflict <- U %>% filter(lat_range > coord_tol | lon_range > coord_tol) %>%
  select(Source, Village, Country, lat_range, lon_range)

## ---- Condense ----
combined_dedup <- condense(U, U$Dup_ID) %>%
  mutate(
    Dup_ID = .grp,
    Genus = as.factor(Genus), Species = as.factor(Species), Country = as.factor(Country)
  ) %>%
  arrange(Dup_ID) %>%
  select(all_of(all_col), Host_Type, Years, N_Records, Dup_ID)

# which merged row each original combined_df row ended up in
dup_map <- dd %>%
  transmute(row_id, Database, Source, Dup_ID = U$Dup_ID[unit]) %>%
  group_by(Dup_ID) %>%
  mutate(N_Records = n()) %>%
  ungroup() %>%
  arrange(Dup_ID, row_id)

stopifnot(sum(combined_dedup$N_Records) == nrow(combined_df))

message("Rows before: ", nrow(combined_df), "  after: ", nrow(combined_dedup),
        "  (", nrow(combined_df) - nrow(combined_dedup), " removed)")
dup_map %>%
  group_by(Dup_ID) %>%
  summarise(n = n(), n_db = n_distinct(Database), .groups = "drop") %>%
  summarise(groups = n(), merged_groups = sum(n > 1), merged_across_databases = sum(n_db > 1), largest_group = max(n)) %>%
  print()
message("Rows that fitted more than one group and joined the first (missing year/host): ", n_ambiguous)
message("Possible duplicates with coordinates > coord_tol apart (see near_miss): ", nrow(near_miss))
message("Accession-linked rows whose coordinates disagree (see acc_coord_conflict): ", nrow(acc_coord_conflict))

write.csv(combined_dedup, "combined_dedup.csv", row.names = FALSE)
write.csv(dup_map, "combined_dedup_map.csv", row.names = FALSE)


#### Hand-Locating Villages ####
no_coord <- combined_dedup[(is.na(combined_dedup$Latitude) | is.na(combined_dedup$Longitude)),]
write.csv(no_coord, "no_coord.csv", row.names = FALSE)
with_coord <- read.csv("with_coord.csv")

combined <- combined_dedup

combined[combined$Dup_ID %in% with_coord$Dup_ID, c("Latitude", "Longitude")] <- with_coord[,c("Latitude", "Longitude")]

#### Adding in Redding #####
str(redding_2021)
head(redding_2021)
unique(redding_2021$LGAs)
redding <- redding_2021[redding_2021$value > 0 & redding_2021$variable == "Confirmed", ]
unique(redding$LGAs)

nigeria <- admin_unit_access("NGA")
nigeria_lga <- unique(nigeria$NAME_2)

redding_lga <- lapply(redding$LGAs, function(vec)trimws(unlist(strsplit(vec, split = ","))))


short_lga <- nigeria_lga[nchar(nigeria_lga) <= 4]
targets <- unique(unlist(redding_lga))

ambiguous <- sapply(short_lga, function(x) {
  sum(grepl(x, targets, ignore.case = TRUE)) > 1
})

short_lga[ambiguous]

sapply(short_lga, function(x) targets[grepl(x, targets, ignore.case = TRUE)])


matched_lga <- vector("list", length = length(redding_lga))
for(i in 1:length(redding_lga)){
  matched_lga[[i]] <- unique(c(nigeria_lga[unlist(sapply(redding_lga[[i]], 
                                                         function(x){grep(x,nigeria_lga, ignore.case = T)}))],
                               nigeria_lga[unlist(sapply(nigeria_lga, 
                                                         function(x){any(grepl(x, redding_lga[[i]], ignore.case = T))}))]))
}


short_lga <- nigeria_lga[nchar(nigeria_lga) <= 4]
targets <- unique(unlist(redding_lga))

ambiguous <- sapply(short_lga, function(x) {
  sum(grepl(x, targets, ignore.case = TRUE)) > 1
})

ambiguous_lga <- gsub("\\s+", "", tolower(short_lga[ambiguous]))

sapply(short_lga, function(x) targets[grepl(x, targets, ignore.case = TRUE)])

matched_lga <- vector("list", length = length(redding_lga))
for(i in 1:length(redding_lga)){
  matched_lga[[i]] <- unique(c(nigeria_lga[unlist(sapply(redding_lga[[i]], 
                                                         function(x){grep(x,nigeria_lga, ignore.case = T)}))],
                               nigeria_lga[unlist(sapply(nigeria_lga, 
                                                         function(x){any(grepl(x, redding_lga[[i]], ignore.case = T))}))]))
  matched_lga[[i]] <- matched_lga[[i]][!(gsub("\\s+", "", tolower(matched_lga[[i]])) %in% ambiguous_lga) |
                                         (gsub("\\s+", "", tolower(matched_lga[[i]])) %in%
                                            gsub("\\s+", "", tolower(unlist(redding_lga[[i]]))))]
}

redding_expanded <- redding %>%
  mutate(match = matched_lga) %>%
  unnest(match)
redding_expanded <- redding_expanded %>%
  mutate(
    Source = as.factor(paste("Redding |",Source)),
    Genus = as.factor("Homo"),
    Species = as.factor("sapiens"),
    Latitude = NA,
    Longitude = NA,
    Ab = as.integer(0),
    Virus = as.integer(1),
    Region = admin1Name,
    Village = LGAs,
    Country = as.factor("Nigeria"),
    Presence = 1,
    Date = Date,
    Year_Start = as.integer(Year),
    Year_End = as.integer(Year),
    Database = as.factor("redding"),
    Host_Type = "Human",
    Years = as.character(Year),
    N_Records = 1,
    Admin = match,
    Dup_ID = max(combined$Dup_ID) + 1:nrow(redding_expanded)
  ) %>%
  select(c(colnames(combined), "Admin"))
