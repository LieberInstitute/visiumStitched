## Check that 'sample_info' has all the 'expected_cols' columns, as needed by
## several functions in visiumStitched. 'call' is used to name the function the
## user called in the error message.
.check_sample_info <- function(
        sample_info, expected_cols, call = rlang::caller_env()) {
    missing_cols <- setdiff(expected_cols, colnames(sample_info))
    if (length(missing_cols) > 0) {
        cli::cli_abort(
            c(
                "Missing at least one of the following columns in
                {.arg sample_info}: {.val {expected_cols}}.",
                "x" = "Missing column{?s}: {.val {missing_cols}}."
            ),
            call = call
        )
    }
    invisible(sample_info)
}
