download_geo <- function(geo_name){
  getGEOSuppFiles(GEO = geo_name, baseDir = "data", filter_regex = "count") #For first time loading
  files <- list.files(file.path("data",geo_name), full.names = TRUE)
  return(files)
}