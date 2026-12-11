library(magenta)

# Copy the original magenta function
drug_list_create_fixed <- magenta:::drug_list_create

# Correct dimension dropping for a single resistance locus
body(drug_list_create_fixed) <- parse(
  text = sub(
    "[, 1:(number_of_resistance_loci)]",
    "[, 1:(number_of_resistance_loci), drop = FALSE]",
    paste(deparse(body(drug_list_create_fixed)), collapse = "\n"),
    fixed = TRUE
  )
)[[1]]
