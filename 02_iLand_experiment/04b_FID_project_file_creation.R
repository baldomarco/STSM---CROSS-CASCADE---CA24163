# this scripts aims to produce different variants of project files.
#
# CORRECTIONS (Dec 2026):
#  1) Seasonal temperatures computed on the same period as precipitation
#     (data_period); before they used the whole table (data).
#  2) One species parameter file, set once (spec.file) and used in the loop;
#     before spec.file said "europe" but the loop wrote "kostelec".
#     Kept "kostelec" = what the existing runs used. Change here if needed.
#  3) Init file name "<plotid>_FID_init.txt" (matches 03b), so the ALS and FID
#     inits cannot overwrite each other in the same init/ folder.
#  4) Project files only for plots that have an init file in ROOT/init/.
#  5) Project files and the variants csv go to a FID-specific folder/name.
#  6) The no-op line case$climfile=="..." is commented.
#  DB_<plotid>.sqlite output names unchanged (the 06 scripts parse them).


rm(list=ls()) 
#Marco Baldo, 2024.05.02
#install.packages("xml2")
#install.packages("methods")

library(RSQLite)
library(dplyr)
library(xml2)
library(methods)
library(readxl)
library(writexl)
library(stringr)

# Import the climate database)
#-------------------------------------------------------------------------
# Connect to the SQLite database
con <- dbConnect(SQLite(), dbname = "C:/iLand/2026/Bialowieza/Project_folder_iLand2.1/database/Bialowieza_climate.sqlite")

# Get the list of tables in the database
tables <- dbListTables(con)

# Create an empty dataframe to store the results
results <- data.frame(dataset = character(),
                      avg_precip_spring = numeric(),
                      avg_precip_summer = numeric(),
                      avg_precip_autumn = numeric(),
                      avg_precip_winter = numeric(),
                      avg_temp_spring = numeric(),
                      avg_temp_summer = numeric(),
                      avg_temp_autumn = numeric(),
                      avg_temp_winter = numeric())

# Loop through each table and import the dataset
for (table_name in tables) {
  # Construct the SQL query to select all data from the current table
  query <- paste("SELECT * FROM", table_name)
  
  # Read the data from the database into a data frame
  data <- dbGetQuery(con, query)
  
  # Filter the data for the time period 1961-1990   (NOTE: the filter below is 2015-2045)
  data_period <- data[data$year >= 2015 & data$year <= 2045, ]
  
  # Calculate the sum of seasonal precipitation
  precip_spring <- sum(data_period$prec[data_period$month %in% c(3, 4, 5)]) / length(unique(data_period$year))
  precip_summer <- sum(data_period$prec[data_period$month %in% c(6, 7, 8)]) / length(unique(data_period$year))
  precip_autumn <- sum(data_period$prec[data_period$month %in% c(9, 10, 11)]) / length(unique(data_period$year))
  precip_winter <- sum(data_period$prec[data_period$month %in% c(12, 1, 2)]) / length(unique(data_period$year))
  
  # Calculate the average temperature per season
  temp_spring <- mean((data_period$min_temp[data_period$month %in% c(3, 4, 5)] + data_period$max_temp[data_period$month %in% c(3, 4, 5)])/2)
  temp_summer <- mean((data_period$min_temp[data_period$month %in% c(6, 7, 8)] + data_period$max_temp[data_period$month %in% c(6, 7, 8)])/2)
  temp_autumn <- mean((data_period$min_temp[data_period$month %in% c(9, 10, 11)] + data_period$max_temp[data_period$month %in% c(9, 10, 11)])/2)
  temp_winter <- mean((data_period$min_temp[data_period$month %in% c(12, 1, 2)] + data_period$max_temp[data_period$month %in% c(12, 1, 2)])/2)
  
  # Add the results to the dataframe
  results <- rbind(results, data.frame(dataset = table_name,
                                       avg_precip_spring = precip_spring,
                                       avg_precip_summer = precip_summer,
                                       avg_precip_autumn = precip_autumn,
                                       avg_precip_winter = precip_winter,
                                       avg_temp_spring = temp_spring,
                                       avg_temp_summer = temp_summer,
                                       avg_temp_autumn = temp_autumn,
                                       avg_temp_winter = temp_winter))
}

# Reset row names
row.names(results) <- NULL

# Close the database connection
dbDisconnect(con)


# Specify the file path for the CSV file
csv_file <- "C:/iLand/2026/Bialowieza/Project_folder_iLand2.1/database/climate_data_synthesis.csv"

# Write the results dataframe to a CSV file
write.csv(results, file = csv_file, row.names = FALSE)

# Print a message indicating that the CSV file has been saved
cat("CSV file saved:", csv_file, "\n")

#-------------------------------------------------------------------------------
# --- Import the deadwood pools ----
#-------------------------------------------------------------------------------
#DWP<- read_excel("C:/iLand/2023/CZ_JH1_C_pools_99_plots.xlsx")  # IMPORT DW POOLS PREVIOUSLY COMPILED

#DWP <- DWP %>% rename(swdC = swdC_kgha,
#                      swdCount = count,
#                      youngRefractoryC = yrC_kgha)

#DWP <- DWP %>% mutate(swdCount = swdCount *4,
#                      otherC = (swdC*0.3)*2 )

#-------------------------------------------------------------------------------
# --- Get list of env tables in the database
#-------------------------------------------------------------------------------
#------  PLOT ID  -----

# --- Load data ---
FID_2015_clean_alive <- readRDS("C:/P/DMP_CROSS_CASCADE/03_rawdata/02_process_storage/FID_2015_clean_alive.rds")
FID_2015_clean_alive <- FID_2015_clean_alive %>% tidyr::drop_na(dbh)


# --- Convert iLand Species ----
sp <- unique(FID_2015_clean_alive$sp_name)
#write.csv(sp, file.path("C:/P/DMP_CROSS_CASCADE/03_rawdata/Species conversion.csv"), row.names = FALSE)
sp_con <- read.csv("C:/P/DMP_CROSS_CASCADE/03_rawdata/Species conversion.csv")

sp_NA<-subset(FID_2015_clean_alive, is.na(FID_2015_clean_alive$sp_name)) 
sp_NA

# First conversion based on the species not present in iLand sp parameters db                    
FID_2015_clean_alive <- FID_2015_clean_alive %>%
  mutate(species = recode(
    species,
    "tipe" = "tipl",
    "saal" = "saca",
    "safr" = "saca",
    "savi" = "saca",
    "masi" = "prse",
    "pyco" = "prse",
    "ulla" = "ulgl",
    "ulca" = "ulgl",
    .default = species
  ))

# Replace the NA
FID_2015_clean_alive <- FID_2015_clean_alive %>%
  mutate(
    species = case_when(
      is.na(species) & sp_ibl == "SL"  ~ "prse",
      is.na(species) & sp_ibl == "WIP" ~ "saca",
      TRUE ~ species
    )
  )

plot <- unique(FID_2015_clean_alive$plotid)

#---- Species proportion -----
sp_prop <- read_excel("C:/P/DMP_CROSS_CASCADE/03_rawdata/02_process_storage/Species_proportion_FID_2015/sp_prop_plot_ba_FID_2015.xlsx")

seed_string <- sp_prop %>%
  group_by(plot) %>%
  summarise(
    externalSeedBackgroundInput =
      paste(
        species,
        sprintf("%.5f", SpeciesProportion),
        collapse = " "),
    .groups = "drop"
  )

# plot <- unique(as.character(na.omit(FID_2015_clean_alive$plotid)))
#--------------------------------------
# this work like I read in one project file which I prepared for this "modification".
# And I made modification based on the table what I create in the first part of the script.
# Second part goes on the records of the table and made the project files based on the values inside the table.


#--- READ IN A BASIC PROJECT FILE ----
basic<-"C:/iLand/2026/Bialowieza/project_files/RUN_L4XL4_06_test_oldgrowth_v2.xml"   # Note that the project file names are the same between ALS and FID but the species in background seeds must be changed. Go into the stored script and DB folder to change them

# The template is edited IN PLACE (xml2), not converted to a list and back:
# this keeps the vertical layout, the indentation and the comments of the RUN_ file
# in every project file that is created.
set_xml <- function(doc, path, value) {
  node <- xml_find_first(doc, paste0("/project/", path))
  if (inherits(node, "xml_missing")) stop("Node not found in the template: ", path)
  xml_text(node) <- as.character(value)
  invisible(doc)
}

print(xml_text(xml_find_first(read_xml(basic), "/project/system/database/climate")))


#------------------------------------- *****

project.files.to.put<-"C:/iLand/2026/Bialowieza/project_files/New folder/FID/"
if (!dir.exists(project.files.to.put)) dir.create(project.files.to.put, recursive = TRUE)

#------------------------------------------------------
#  CREATE THE VARIANTS:

# We have climate, browsing and winds

#climates<-c("refclim","HadGEM2_CCLM_rcp45","HadGEM2_CCLM_rcp85",
#           "CNRM_ALADIN53_rcp45","CNRM_ALADIN53_rcp85",
#          "EC-EARTH_RACMO22E_r1_rcp45","EC-EARTH_RACMO22E_r1_rcp85",
#         "MPI_CCLM_rcp45","MPI_CCLM_rcp85",
#        "NCC_HIRHAM5_rcp45","NCC_HIRHAM5_rcp85")

# we have 50 wind variants
# winds<-c("w1", "w2", "w3")
# browsings<-c(0,0.5,1,2)

#---- ROOT WITHIN PROJECT ----
homeroot<-"C:/iLand/2026/Bialowieza/Project_folder_iLand2.1/"     # this is the ssd disk, homeroot where the model is run and the outputs are produced

ROOT<-"C:/iLand/2026/Bialowieza/Project_folder_iLand2.1/"         # this supposed to be the mounted disk

env.root<-paste0(ROOT,"gis/env_table/")
abe.root<-paste0(ROOT,"abe/")
climate.root<-paste0(ROOT,"database/")
init<-paste0(ROOT,"init/")
gis.root<-paste0(ROOT,"gis/")
spec.root<-paste0(ROOT,"database/")

#env.file<-paste0(env.root,"Environment_",plot,".txt")  # Set the climate
#env.file
# Generate init_name by removing first 10 characters from plot variable
# init_name <- paste0(substr(plot, 0, nchar(plot)), "_init.txt")
init_suffix <- "_FID_init.txt"   # must match 03b

init_name <- paste0(plot, init_suffix)
init_name
stand.grid<-paste0("gis/plot_work.asc")
env.grid<-paste0("gis/environment_grid_plot.asc")
#env.file<-paste0("gis/Environment_110.txt") 

outputfoldername<-paste0("output")

# Get list of simulation folders
# simulation_folders <- list.files("gis/", pattern = "^[0-9]+$", full.names = TRUE)

#spec.file<-paste0('species_param_europe_allometry_20220603_CZ.sqlite')
spec.file<-paste0('species_param_kostelec_allometry_20220603_CZ.sqlite')   # the one actually written in the loop so far

#init.file<-paste0(root,"init/")
# ---- VARIABLE TABLE ----
variants.table<-data.frame(#time.event.file=clim_name,
  plot=plot,
  mng.script=paste0(abe.root,"01_abe_bottoms_up_L1_10_unmanaged.js"), # Change here from abe.root to "abe/....js" if want to avoid the long path but work anyways. Same below with the csv
  csv.file=paste0(abe.root,"CZ_stand_types.csv"),
  salvaging=0.7,
  stand.grid=stand.grid,
  env.grid=env.grid,
  #env.file=env.file, 
  spec.file=spec.file,
  home.root=homeroot,
  output.foldername=outputfoldername,
  init_file=paste0("init/",init_name)
  #swdC = DWP$swdC,
  #youngRefractoryC = DWP$youngRefractoryC,
  #swdCount = DWP$swdCount,
  #otherC = DWP$otherC
)

variants.table <- variants.table %>%left_join(seed_string, by = "plot")

variants.table<-cbind(variants.table, project_file_name=paste0("Project_FID_", plot, ".xml"))
variants.table

variants.table<-cbind(variants.table,output_file_name=paste0("FID_DB_", plot, ".sqlite"))
variants.table

variants.table<-cbind(variants.table,log_file_name=paste0("FID_log_", plot, ".txt"))
variants.table


write.csv(variants.table,paste0(ROOT,"project.files.to.put_FID.csv"), quote=F, row.names = F)
#write.csv(variants.table.all,"C:/Users/xzims001/Documents/PROJECT_FILES_WHAT_IF/spinup/Whatif_20200325.csv", quote=F, row.names = F)

#-----------------------------------------------------------------------------------------------------------------------------------------------------------

# now we have the plan, so lets create the project files:
n<-length(variants.table[,1])

# ---- CLIMATE SIMULATION TABLE ----
#----------------------- REFLCIM!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
# For the reference climate I want to have 300 years, but not repeating the same year after each other!
library(markovchain)
first30<-as.character(c(0:29))
# transition matrix: each state can go to another state with probability 1/30
tmatrix<-matrix(1/29, 30,30)
for (dd in 1:30) {
  tmatrix[dd,dd]<-0
}

# Markov chain
chain <- new("markovchain", states = first30, transitionMatrix = tmatrix)
# sample the Markov chain
ll<-as.numeric(rmarkovchain(n = 400, chain))

# this is the final order (ll):
refrandomCLIM<-c(0,1,2,3,4,5,6,7,8,9,10,11,1,15,27,29,9,7,5,25,11,3,15,12,28,19,24,14,24,29,21,5,29,26,1,19,2,13,6,23,12,21,25,29,16,22,10,19,11,2,9,22,2,7,1,7,2,22,10,15,6,7,10,14,2,24,11,16,27,14,24,29,28,4,9,16,12,0,28,29,16,25,18,9,29,23,14,1,16,27,29,17,4,25,5,21,10,18,13,18,26,9,15,1,5,26,18,6,18,1,15,7,27,7,13,26,14,24,9,4,22,24,6,16,14,4,27,23,19,2,10,9,12,16,17,6,13,22,27,6,28,3,25,22,28,5,15,23,19,24,22,4,7,16,28,26,27,11,17,9,24,17,25,27,16,15,25,21,18,9,22,16,13,15,22,29,18,26,18,23,13,4,22,5,28,17,15,10,18,3,22,7,6,0,12,4,27,20,15,29,15,17,21,6,17,15,2,17,16,27,13,18,3,5,2,4,23,24,19,3,26,24,9,17,13,29,4,1,13,10,21,6,28,16,24,20,22,17,28,5,12,29,13,9,12,21,12,24,26,20,8,7,17,25,29,3,9,14,11,15,7,14,8,22,6,16,29,6,4,18,26,20,8,4,25,10,1,9,7,15,16,3,26,3,2,17,16,25,22,18,0,10,1,22,10,16,17,12,21,13,1,22,21,22,11,26,3,6,5,7,1, 9 ,22 ,14 ,27 ,22 ,19 , 7  ,1  ,2 ,26 , 1 ,16 ,13 , 2 ,28 ,23 ,20 , 5 ,17 ,22 ,20 ,19 , 1 , 0 ,21, 12 ,29 , 5 ,10 , 5 ,17 ,21 ,27 ,22 ,15 ,22 ,19  ,9 , 4 ,22 ,21 ,17 , 4 , 1 ,22 ,25 ,16  ,4 ,10,27 ,15 ,25 ,20 ,27 ,23  ,0 ,29 ,18, 21  ,1 ,20  ,4  ,7  ,6 ,18  ,1  ,2 ,23 ,11 ,13 ,29 ,24 ,11 ,17, 15  ,1  ,7, 11,  3, 23, 24, 14, 22,  2, 12,  5,  9, 23, 22,  0, 20, 11, 13, 20, 14, 16,  6, 24,12) 
#refrandomCLIM <- as.numeric(rmarkovchain(n = 400, chain))


#----------------------- SCENARIO!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

# for climate change we need 2021-2100: 80year, than replicate the last 25 year randomly. to have 300y: 

last25<-as.character(c(55:79))
# transition matrix: each state can go to another state with probability 1/30
tmatrix<-matrix(1/24, 25,25)
for (dd in 1:25) {
  tmatrix[dd,dd]<-0
}

chain <- new("markovchain", states = last25, transitionMatrix = tmatrix)
# sample the Markov chain
ll2<-as.numeric(rmarkovchain(n = 220, chain))


# this is the final order:
last220<-c(77,73,64,73,71,69,67,71,59,67,65,71,62,76,68,59,67,74,55,60,74,62,57,60,55,68,59,74,75,68,62,60,56,62,79,75,79,70,76,77,71,79,69,58,77,56,64,58,76,77,68,57,70,74,63,62,65,56,79,63,57,62,68,71,63,62,61,77,55,57,55,61,78,60,71,56,63,64,63,69,74,65,55,74,59,76,78,58,78,64,63,66,70,65,72,63,59,79,68,69,63,76,62,60,71,67,76,79,74,61,60,79,77,70,74,59,57,61,78,67,74,70,56,60,66,67,59,61,65,68,69,58,72,58,69,76,71,67,71,75,65,79,74,75,71,72,59,69,73,62,69,77,76,77,76,55,79,70,61,79,66,60,78,72,68,65,75,66,57,78,77,64,63,69,67,70,72,57,71,70,72,58,60,63,79,66,78,66,58,65,73,71,73,55,62,61,57,64,76,75,62,55,79,68,71,69,57,76,71,61,65,74,72,76,58,59,58,77,59,62)

scenrandomCLIM<-c(0:79,last220)

n<-nrow(variants.table)
for (i in 1:n) {
  
  case<-variants.table[i,]
  print(case)  
  doc <- read_xml(basic)      # fresh copy of the template for every project file
  
  #set_xml(doc, "system/path/home", case$home.root)
  set_xml(doc, "system/path/output", case$output.foldername)
  set_xml(doc, "system/database/out", case$output_file_name)
  #set_xml(doc, "system/database/climate", case$climfile)
  
  # LOG FILE
  set_xml(doc, "system/logging/logFile", paste0("log/", case$log_file_name))
  
  # TIME EVENTS - WIND ACTIVATION
  set_xml(doc, "model/world/timeEventsEnabled", "false")
  
  # Activate in case you have wind event and put the name of the txt wind event file at the place of time.event.file
  #set_xml(doc, "model/world/timeEventsFile", case$time.event.file)
  
  # CLIMATE (in case you will have climate change scenarios)
  # year numbering start at 0
  
  # Add in case of climate change
  # set_xml(doc, "model/climate/randomSamplingEnabled", "true")
  # set_xml(doc, "model/climate/randomSamplingList", paste0(as.character(scenrandomCLIM), collapse=' '))
  # set_xml(doc, "model/climate/batchYears", "80")  #2021-2100
  
  #  if (case$climfile=="E:/2023/20230801_browsing_revision/browsing_esperiment/database/CZ_region_1961-2018_20211208f.sqlite"){
  #  set_xml(doc, "model/climate/randomSamplingList", paste0(as.character(refrandomCLIM), collapse=' '))
  #  set_xml(doc, "model/climate/batchYears", "30")
  #  }
  
  # case$climfile=="C:/iLand/2026/Bialowieza/Project_folder_iLand2.1/database/Bialowieza_climate.sqlite"   # no-op (no if), kept as note
  set_xml(doc, "model/climate/randomSamplingList", paste0(as.character(refrandomCLIM), collapse=' '))
  set_xml(doc, "model/climate/batchYears", "30")
  
  # CO2
  set_xml(doc, "model/species/CO2Response/compensationPoint", 80)
  set_xml(doc, "model/species/CO2Response/beta0", 0.15)
  
  # species parameter file
  #set_xml(doc, "system/database/in", "species_param_kostelec_allometry_20220603_CZ.sqlite")
  set_xml(doc, "system/database/in", case$spec.file)
  
  # gis tables
  
  # enviroment file and grid
  set_xml(doc, "model/world/environmentGrid", case$env.grid)
  #set_xml(doc, "model/world/environmentFile", case$env.file)
  
  # stand grid
  set_xml(doc, "model/world/standGrid/fileName", case$stand.grid)
  
  # Init trees input table with age
  set_xml(doc, "model/initialization/file", case$init_file)
  
  #species proportion
  #set_xml(doc, "model/settings/seedDispersal/externalSeedBackgroundInput", case$externalSeedBackgroundInput)
  #  piab, algl, pisy, bepe, bepu, cabe, tipl, quro, frex, saca, potr, acpl, ulgl, soau, prse, qupe, acps
  
  #--- init C input tables -----
  #set_xml(doc, "model/site/youngRefractoryC", case$youngRefractoryC)
  
  # Deadwood pools
  #set_xml(doc, "model/initialization/snags/swdC", case$swdC)
  
  #set_xml(doc, "model/initialization/snags/swdC", case$swdC)
  #set_xml(doc, "model/initialization/snags/swdCount", case$swdCount)
  #set_xml(doc, "model/initialization/snags/otherC", case$otherC)
  #set_xml(doc, "model/initialization/snags/otherAbovegroundFraction", 0.3)
  
  # MANAGEMENT
  set_xml(doc, "model/management/enabled", "true")
  set_xml(doc, "model/management/file", "")
  set_xml(doc, "model/management/abeEnabled", "true")
  set_xml(doc, "model/management/abe/file", case$mng.script)
  set_xml(doc, "model/management/abe/agentDataFile", case$csv.file)
  
  
  # Browsing
  set_xml(doc, "model/settings/browsing/enabled", "true")
  set_xml(doc, "model/settings/browsing/browsingPressure", 0)
  
  
  # Barkbeetle module
  set_xml(doc, "modules/barkbeetle/enabled", "true")
  set_xml(doc, "modules/barkbeetle/backgroundInfestationProbability", "0.000685")
  set_xml(doc, "modules/barkbeetle/stormInfestationProbability", "0.05")
  set_xml(doc, "modules/barkbeetle/baseWinterMortality", "0.4")
  set_xml(doc, "modules/barkbeetle/cohortsPerGeneration", "20")
  set_xml(doc, "modules/barkbeetle/cohortsPerSisterbrood", "30")
  set_xml(doc, "modules/barkbeetle/deadTreeSelectivity", "1")
  set_xml(doc, "modules/barkbeetle/initialInfestationProbability", "0.000015")
  set_xml(doc, "modules/barkbeetle/referenceClimate/tableName", "pol_175")  #case$plot
  #   
  
  # SALVAGE
  set_xml(doc, "user/salvage/remove", case$salvaging)  #---------------- FIXED NOW
  
  #---- Write XML document ----
  
  # Generate a unique filename for this XML document
  out <- paste0(project.files.to.put, case$project_file_name)
  
  # Write XML document to file
  write_xml(doc, out, option = "as_xml")
  
}     # close the loop of creating project files

shell<-paste0(project.files.to.put,"Bialowieza_run_all.bat")
write.table(paste0("ilandc.exe ", variants.table$project_file_name," 50"), shell, row.names = F,col.names = F,quote = F)


