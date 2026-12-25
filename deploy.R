# Deploy to shinyapps.io  (run once: rsconnect::setAccountInfo(name=, token=, secret=))
# Run from the project root:  source("deploy.R")
rsconnect::deployApp(
  appDir = ".", appName = "java-climate-ga2",
  appFiles = c("global.R", "ui.R", "server.R", "DESCRIPTION",
               list.files("R", full.names = TRUE),
               "data/indonesia_java_climate_1964_2014.csv"),
  forceUpdate = TRUE)
