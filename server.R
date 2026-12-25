function(input, output, session) {
  eng <- mod_mle_engine_server("mle", dat0)               # Tab 2 (+ summary tables of Tab 4)
  mod_eda_server("eda", dat0)                             # Tab 1
  mod_diag1_server("diag1",                               # Tab 4: density / ECDF overlays
                   x_reactive = reactive(eng$series()$x),
                   dist_reactive = eng$dist,
                   mle_res_reactive = eng$fit,
                   var_label_reactive = eng$var_label)
  mod_surface_diag2_server("surf", eng)                   # Tab 3 + Tab 4 (Q-Q, residuals, GOF)
  
  ga2_server(input, output, session, dat0)                # GA2 tabs

  # Home-page navigation buttons
  go <- function(id, tab) observeEvent(input[[id]], updateNavbarPage(session, "tabs", selected = tab))
  go("go_eda", "1. Explore Data");        go("go_fit", "2. Fit Model (MLE)")
  go("go_surf", "3. Likelihood Surfaces"); go("go_diag", "4. Check & Interpret")
}
