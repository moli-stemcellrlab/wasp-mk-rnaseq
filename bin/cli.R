# Command-line handling shared by the analysis scripts.
#
# Arguments are given as --name=value. Every name in `required` must be
# present; `defaults` fills in the optional ones. Arguments listed in
# `input_files` or `input_dirs` must exist, so a wrong path stops the script
# before any work is done.

cli_args <- function(required, defaults = list(), input_files = character(),
                     input_dirs = character()) {
  raw <- commandArgs(trailingOnly = TRUE)
  well_formed <- grepl("^--[A-Za-z_]+=.+", raw)
  if (!all(well_formed)) {
    stop("Arguments must look like --name=value; got: ", paste(raw[!well_formed], collapse = " "))
  }
  values <- as.list(sub("^--[A-Za-z_]+=", "", raw))
  names(values) <- sub("^--([A-Za-z_]+)=.*", "\\1", raw)

  missing <- setdiff(required, names(values))
  if (length(missing)) stop("Missing argument(s): ", paste0("--", missing, collapse = ", "))
  unknown <- setdiff(names(values), c(required, names(defaults)))
  if (length(unknown)) stop("Unknown argument(s): ", paste0("--", unknown, collapse = ", "))

  args <- modifyList(defaults, values)
  for (a in input_files) if (!file.exists(args[[a]])) stop("--", a, ": file not found: ", args[[a]])
  for (a in input_dirs)  if (!dir.exists(args[[a]]))  stop("--", a, ": directory not found: ", args[[a]])
  args
}
