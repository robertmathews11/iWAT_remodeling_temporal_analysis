# Download renv package if it does not exist
if (!requireNamespace("renv")) {
  install.packages("renv")
}

# Read the lock file for packages
lock   <- renv::lockfile_read("renv.lock")
lock_r <- numeric_version(lock$R$Version)

# Restore and install packages for this pipeline
renv::restore(prompt = FALSE)

# Check input folders and throw warning if they are not present
dirs <- c("app/", "data/")
if(all(dir.exists(dirs))){
  message("Successfully identified Inputs: ",paste0(dirs, sep = " "))
} else {
  warning("Unable to identify input data directories: ",paste0(dirs, sep = " "))
}
