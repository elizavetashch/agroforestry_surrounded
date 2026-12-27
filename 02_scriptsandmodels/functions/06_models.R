random_terms <- "s(key34, bs = \"re\")"

model_terms_library <- c(
  crop      = "crop_unified",
  env       = "treeage + ACSage + PC1_c + PC1_s + sd_slope",
  env_ctrl  = "PC1_c + PC1_s + sd_slope",
  beyond_param = "s(swf_beyond, k = 3) + l_shdi + l_contag + l_ed",
  beyondp_param = "swf_beyond + l_shdi + l_contag + l_ed",
  beyond    = "s(swf_beyond, k = 3) + s(l_shdi, k = 3) + l_contag + l_ed",
  beyond_fn = "s(R, by = SWF, k = 4) + s(l_shdi, k = 3) + l_contag + l_ed",
  beyond_fn_param = "s(R, by = SWF, k = 4) + l_shdi + l_contag + l_ed",
  dist      = "s(distance_to_tree_strip, k = 5)",
  dist_crop = "s(distance_to_tree_strip, k = 5, by = crop_unified)",
  dist_age  = "ti(distance_to_tree_strip, treeage, k = c(5, 5))",
  infield   = "s(prop_swf_within, k = 3)",
  infield_p   = "prop_swf_within",
  int_swf   = "ti(swf_beyond, prop_swf_within, k = c(3, 3))",
  int_shdi  = "ti(l_shdi, prop_swf_within, k = c(3, 3))"
)

# control = TRUE: same models for the control fields, without the terms that need trees
# (distance, distance x tree age, tree age, ACS age); models that become identical are dropped
model_formulas <- function(response = "yield_tha", crop_main = TRUE, control = FALSE) {
  f <- function(keys) {
    if (!crop_main) keys <- setdiff(keys, "crop")
    if (control) {
      keys <- setdiff(keys, c("dist", "dist_crop", "dist_age"))
      keys[keys == "env"] <- "env_ctrl"
    }
    paste(response, "~", paste(c(model_terms_library[keys], random_terms), collapse = " + "))
  }
  baseline <- c("crop", "env")
  h1 <- c("crop", "env", "beyond")
  h1p <- c("crop", "env", "beyond_param")
  h2 <- c(h1, "dist_crop", "dist_age", "infield")
  h2p <- c(h1p, "dist_crop", "dist_age", "infield")
  
  specs <- list(
    m00_baseline  = list(h = "Baseline: regional model, including crop and environmental characteristics", keys = baseline),
    m01_crop.env.beyond  = list(h = "H1 baseline: regional model with SWF mean in the surrounding landscape (SWF & Shannon's smooth terms)", keys = h1),
    m01p_crop.env.beyond  = list(h = "H1 baseline: regional model with SWF mean in the surrounding landscape (Shannon's linear) ", keys = h1p),
    m01pp_crop.env.beyond  = list(h = "H1 baseline: regional model with SWF mean in the surrounding landscape (SWF & Shannon's linear terms)", keys = c("crop", "env", "beyondp_param")),
    m01_c.s.b.dist  = list(h = "H1: + distance to tree strip (SWF & Shannon's smooth terms)", keys = c(h1, "dist")),
    m01p_c.s.b.dist  = list(h = "H1: + distance to tree strip (Shannon's linear)", keys = c(h1p, "dist")),
    m01b_c.s.b.dist.bycrop = list(h = "H1: + distance to tree strip by crop (SWF & Shannon's smooth terms)", keys = c(h1, "dist_crop")),
    m01bp_c.s.b.dist.bycrop = list(h = "H1: + distance to tree strip by crop (Shannon's linear)", keys = c(h1p, "dist_crop")),
    m01c_c.s.b.dist.bycrop.bytage = list(h = "H1: + distance by crop + distance x tree age (SWF & Shannon's smooth terms)", keys = c(h1, "dist_crop", "dist_age")),
    m01cp_c.s.b.dist.bycrop.bytage = list(h = "H1: + distance by crop + distance x tree age (Shannon's linear)", keys = c(h1p, "dist_crop", "dist_age")),
    m01cpp_c.s.b.dist.bycrop.bytage = list(h = "H1: + distance by crop + distance x tree age (SWF & Shannon's linear terms)", keys = c("crop", "env", "beyondp_param", "dist_crop", "dist_age")),
    m01d_c.s.bfn.bycrop.bytage = list(h = "SWF: m01c with the functional SWF effect by distance from the field boundary instead of mean SWF (Shannon's smooth)",
                keys = c("crop", "env", "beyond_fn", "dist_crop", "dist_age")),
    m01dp_c.s.bfn.bycrop.bytage = list(h = "SWF: m01c with the functional SWF effect by distance from the field boundary instead of mean SWF (Shannon's linear)",
                keys = c("crop", "env", "beyond_fn_param", "dist_crop", "dist_age")),
    m02_c.s.b.dist.bycrop.bytage.swfwithin  = list(h = "H2 baseline: m01c + in-field complexity, no interaction (SWF & Shannon's smooth terms)", keys = h2),
    m02p_c.s.b.dist.bycrop.bytage.swfwithin  = list(h = "H2 baseline: m01c + in-field complexity, no interaction (Shannon's linear)", keys = h2p),
    m02pp_c.s.bp.dist.bycrop.bytage.swfwithin  = list(h = "H2 baseline: m01c + in-field complexity, no interaction (SWF & Shannon's linear terms)", keys = c("crop", "env", "beyondp_param", "dist_crop", "dist_age", "infield")),
    m02b_c.s.b.d.bc.bt.int_swf = list(h = "H2: SWF beyond x in-field complexity (SWF & Shannon's smooth terms)", keys = c(h2, "int_swf")),
    m02bp_c.s.b.d.bc.bt.int_swf = list(h = "H2: SWF beyond x in-field complexity (Shannon's linear)", keys = c(h2p, "int_swf")),
    m02c_c.s.b.d.bc.bt.int_shdi = list(h = "H2: Shannon diversity x in-field complexity (SWF & Shannon's smooth terms)", keys = c(h2, "int_shdi")),
    m02cp_c.s.b.d.bc.bt.int_shdi = list(h = "H2: Shannon diversity x in-field complexity (Shannon's linear)", keys = c(h2p, "int_shdi")),
    m02d_c.s.b.d.bc.bt.int_swf.int_shdi = list(h = "H2: SWF beyond and Shannon diversity x in-field complexity (SWF & Shannon's smooth terms)", keys = c(h2, "int_swf", "int_shdi")),
    m02dp_c.s.b.d.bc.bt.int_swf.int_shdi = list(h = "H2: SWF beyond and Shannon diversity x in-field complexity (Shannon's linear)", keys = c(h2p, "int_swf", "int_shdi"))
  )
  
  out <- data.frame(
    name       = names(specs),
    hypothesis = vapply(specs, `[[`, character(1), "h"),
    formula    = vapply(specs, function(s) f(s$keys), character(1)),
    row.names  = NULL,
    stringsAsFactors = FALSE
  )
  if (control) out[!duplicated(out$formula), ] else out
}

fit_model <- function(data, spec) {
  f <- stats::as.formula(spec$formula)
  list(
    name       = spec$name,
    hypothesis = spec$hypothesis,
    formula    = spec$formula,
    fit_ml     = mgcv::gam(f, data = data, family = Gamma(link = "log"), method = "ML"),
    fit        = mgcv::gam(f, data = data, family = Gamma(link = "log"), method = "REML")
  )
}