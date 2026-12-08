# TEMPORARY DUPLICATE of src/panoply_common/panoply_params.R -- do not edit here.
# The panoply_scion image can't be built FROM panoply_common yet (R version mismatch), so it
# doesn't inherit the shared helper and carries its own copy. Once the Docker images are
# revamped and panoply_scion is built FROM panoply_common, delete this file; the scripts'
# source("/prot/proteomics/Projects/PGDAC/src/panoply_params.R") will then find the
# panoply_common copy at the same path. Everything below this header is identical to the
# original (test/test_panoply_params.R checks that the two haven't drifted apart).
#
# Generic parameter resolution for PANOPLY module scripts (optparse + master-parameters.yaml).
#
# A module script declares its parameters as optparse options WITHOUT built-in defaults and
# calls panoply_resolve_params() right after parse_args(). Each parameter is then taken from,
# in order of precedence:
#   1. the command line (i.e. an override passed in by the WDL),
#   2. the module's section of master-parameters.yaml (--yaml),
#   3. other yaml sections named in `fallback_sections`, then paths named in `global_keys`
#      (e.g. a global PANOPLY parameter such as global_parameters$gene_mapping$gene_id_col),
# and the script stops, listing every parameter that could not be resolved, otherwise. Values
# are coerced to the type declared on the optparse option (yaml reads `weight_threshold: 0`
# as an integer, `seed: 2023` as an integer, ...), and a table of the final values and where
# each came from is written to stderr.
#
# Usage:
#   source("/prot/proteomics/Projects/PGDAC/src/panoply_params.R")
#   option_list <- list(
#     make_option("--target_fdr", type = "double"),   # no default= : the yaml supplies it
#     make_option("--yaml", type = "character", dest = "yaml_file"),
#     ...
#   )
#   opt <- parse_args(OptionParser(option_list = option_list))
#   opt <- panoply_resolve_params(opt, option_list, section = "panoply_scion", params = "target_fdr")
#
# This file lives in src/panoply_common/, so every image built FROM panoply_common finds it at
# /prot/proteomics/Projects/PGDAC/src/panoply_params.R. (panoply_scion can't be built FROM
# panoply_common yet and carries a temporary duplicate, src/panoply_scion/panoply_params.R:
# keep the two identical until that is cleaned up.)

# Walks a "$"-separated key path (e.g. "global_parameters$gene_mapping$gene_id_col") down a
# nested list; NULL if any step is missing. Uses exact matching, unlike `$`.
.panoply_get_path <- function(x, path) {
  for (key in strsplit(path, "$", fixed = TRUE)[[1]]) {
    if (!is.list(x)) return(NULL)
    x <- x[[key]]
    if (is.null(x)) return(NULL)
  }
  x
}

# Coerces a resolved value to the optparse option's declared type, erroring (with the
# parameter's name) rather than silently producing NA or truncating.
.panoply_coerce <- function(name, value, type) {
  bad <- function() {
    stop("Parameter '", name, "' has value '", paste(value, collapse = ", "),
         "', which is not a valid ", type, ".", call. = FALSE)
  }
  if (length(value) != 1) bad()
  coerced <- suppressWarnings(switch(type,
    character = as.character(value),
    double    = as.double(value),
    integer   = {
      d <- as.double(value)
      if (!is.na(d) && d != round(d)) bad()  # 0.5 must not silently become 0
      as.integer(d)
    },
    logical   = as.logical(value),
    stop("Parameter '", name, "' has unsupported option type '", type, "'.", call. = FALSE)
  ))
  if (is.na(coerced)) bad()
  coerced
}

#' Fills in command-line options that were not given from master-parameters.yaml.
#'
#' @param opt the list returned by optparse::parse_args(); options not given on the command
#'   line must be absent/NULL, i.e. have no default in `option_list`.
#' @param option_list the list of optparse options the script was built from; supplies each
#'   parameter's type.
#' @param section name of the module's top-level section in the yaml (e.g. "panoply_scion").
#' @param params names (the options' `dest`, i.e. names in `opt`) to resolve.
#' @param yaml_file path to master-parameters.yaml, or NULL to require every parameter on
#'   the command line.
#' @param yaml_keys named character vector, option name -> key in the yaml section, for
#'   options whose yaml key differs (e.g. c(weightthreshold = "weight_threshold")). Keys
#'   may be "$"-separated paths into nested sections.
#' @param global_keys named character vector, option name -> "$"-separated path from the
#'   yaml's root, consulted when the module section does not provide the parameter.
#' @param fallback_sections other top-level yaml sections to search (in order) after
#'   `section`, using the same key.
#' @param optional names in `params` that may stay NULL without being an error.
#' @return `opt`, with every resolvable parameter filled in and coerced. Stops, listing
#'   what is missing, if a non-optional parameter cannot be resolved.
panoply_resolve_params <- function(opt, option_list, section, params,
                                   yaml_file = opt$yaml_file,
                                   yaml_keys = NULL, global_keys = NULL,
                                   fallback_sections = NULL, optional = NULL) {
  types <- vapply(option_list, function(o) o@type, "")
  names(types) <- vapply(option_list, function(o) o@dest, "")
  unknown <- setdiff(params, names(types))
  if (length(unknown) > 0) {
    stop("panoply_resolve_params: no optparse option(s) named: ", paste(unknown, collapse = ", "),
         call. = FALSE)
  }

  from <- character(0)
  for (name in params) {
    if (!is.null(opt[[name]])) from[[name]] <- "command line"
  }

  # only touch the yaml if something still needs it, so a fully command-line-driven run
  # works without one
  unresolved <- setdiff(params, names(from))
  if (length(unresolved) > 0 && !is.null(yaml_file)) {
    if (!file.exists(yaml_file)) stop("Parameter file '", yaml_file, "' does not exist.", call. = FALSE)
    if (!requireNamespace("yaml", quietly = TRUE)) {
      stop("Reading a parameter file requires the 'yaml' package.", call. = FALSE)
    }
    master <- yaml::read_yaml(yaml_file)
    if (is.null(master[[section]])) {
      stop("The parameter file '", yaml_file, "' does not contain a '", section, "' section. ",
           "Please check that the yaml file is a current master-parameters file.", call. = FALSE)
    }
    key_of <- function(name) if (name %in% names(yaml_keys)) yaml_keys[[name]] else name
    for (name in unresolved) {
      value <- .panoply_get_path(master[[section]], key_of(name))
      source <- paste0("yaml: ", section)
      for (fb in fallback_sections) {
        if (!is.null(value)) break
        value <- .panoply_get_path(master[[fb]], key_of(name))
        source <- paste0("yaml: ", fb)
      }
      if (is.null(value) && name %in% names(global_keys)) {
        value <- .panoply_get_path(master, global_keys[[name]])
        source <- paste0("yaml: ", global_keys[[name]])
      }
      if (!is.null(value)) {
        opt[[name]] <- value
        from[[name]] <- source
      }
    }
  }

  missing <- setdiff(params, c(names(from), optional))
  if (length(missing) > 0) {
    stop("Missing parameter(s): ", paste(missing, collapse = ", "), ". Please either ",
         if (is.null(yaml_file)) "provide a master-parameters file (--yaml) with " else "check that the yaml has ",
         "them in its '", section, "' section, or pass them on the command line.", call. = FALSE)
  }

  for (name in names(from)) opt[[name]] <- .panoply_coerce(name, opt[[name]], types[[name]])

  shown <- names(from)
  message(section, " parameters (command line > yaml):\n",
          paste0("  ", shown, " = ", vapply(shown, function(n) as.character(opt[[n]]), ""),
                 "  [", from[shown], "]", collapse = "\n"))
  opt
}
