
library(RSQLite)
library(readr) 
library(optparse) 

# --- Configuration ---

option_list=list(
  make_option(c("-i","--input"),type="character", default = NULL, help="annot.db file of the UFDIchip"),
  make_option(c("-o","--output"),type="character", default = NULL, help="annot.csv file"),
  make_option(c("-t","--table_name"),type="character", default="Annotations", help="table name to extract")
)
opt_parser=OptionParser(option_list = option_list)
opt=parse_args(opt_parser) #list of the args

# ---------------------

tryCatch({
  # 1. Establish a connection to the SQLite database
  conn <- dbConnect(RSQLite::SQLite(), opt$input)
  
  # 2. Query data from the specified table into an R data frame
  # Using paste0 to dynamically create the SQL query string
  query <- paste0("SELECT * FROM ", opt$table_name)
  data_frame <- dbGetQuery(conn, query)
  
  # 3. Disconnect from the database
  dbDisconnect(conn)
  
  # 4. Write the data frame to a CSV file
  # Use write_csv from the 'readr' package (recommended: faster and doesn't write row names by default)
  #write_csv(data_frame, opt$output)
  write.table(data_frame, opt$output, quote=T, sep=",", row.names=F)
  cat(paste("Successfully exported table '", opt$table_name, "' to '", opt$output, "'\n", sep=""))
  
}, error = function(e) {
  cat("An error occurred: ", e$message, "\n")
  # Ensure connection is closed if an error occurs
  if(exists("conn") && dbIsValid(conn)) {
    dbDisconnect(conn)
    cat("Database connection closed due to an error.\n")
  }
})
