# GA2 modules: inference/ANOVA (Tab 5), GLM (Tab 6), outliers (Tab 7)
VARS <- c("Solar radiation (W/m2)"="sw_rad_wm2", "Evapotranspiration (mm/day)"="evap_mm_day", "Specific humidity (g/kg)"="qair_g_kg")
PAL <- c("#0072B2","#E69F00","#009E73","#CC79A7","#D55E00","#56B4E9")
EL <- c(1965,1972,1982,1987,1991,1997,2009); LA <- c(1973,1975,1988,1998,1999,2007,2010)
enso <- function(y) ifelse(y %in% EL,"El Nino onset", ifelse(y %in% LA,"La Nina","Other"))
monthly <- function(d) { m <- aggregate(d[,unname(VARS)], d[,c("year","month","season")], mean)
  m <- m[order(m$year,m$month),]; m$time <- (m$year-min(m$year))+(m$month-.5)/12
  m$decade <- paste0(10*(m$year%/%10),"s"); m$enso <- enso(m$year); m }

# outlier scores, computed within calendar month so the monsoon cycle is not flagged
flag_outliers <- function(d, var, method, k, p) {
  zm <- function(x) ave(x, d$month, FUN=function(v) (v-mean(v))/sd(v))
  if (method=="Mahalanobis") {
    Z <- sapply(d[,unname(VARS)], zm); d$score <- mahalanobis(Z, colMeans(Z), cov(Z)); d$flag <- d$score > qchisq(p,3)
  } else if (method=="IQR") {
    d$score <- ave(d[[var]], d$month, FUN=function(v){q<-quantile(v,c(.25,.75)); pmax(q[1]-v, v-q[2],0)/diff(q)})
    d$flag <- d$score > k
  } else {
    d$score <- if (method=="Z-score") zm(d[[var]]) else ave(d[[var]], d$month, FUN=function(v) .6745*(v-median(v))/mad(v,constant=1))
    d$flag <- abs(d$score) > k
  }
  d$enso <- enso(d$year); d }

side <- function(...) sidebarPanel(width=3, ...)
ga2_tabs <- list(
  tabPanel("5. Tests & ANOVA", icon=icon("scale-balanced"), sidebarLayout(
    side(selectInput("a_var","Variable",VARS), selectInput("a_grp","Compare across",c("Monsoon season"="season","Decade"="decade","ENSO phase"="enso")),
         helpText("Uses one mean per year (per season) to reduce daily autocorrelation.")),
    mainPanel(width=9, uiOutput("a_msg"), plotlyOutput("a_plot"), h5("Test results"), tableOutput("a_tab"),
              h5("Tukey pairwise comparisons"), DTOutput("a_tuk")))),
  tabPanel("6. GLM", icon=icon("sliders"), mod_glm_ui("glm")),
  tabPanel("7. Outliers", icon=icon("triangle-exclamation"), sidebarLayout(
    side(selectInput("o_method","Method",c("Mahalanobis","Z-score","Modified Z","IQR")), selectInput("o_var","Variable to display",VARS),
         conditionalPanel("input.o_method=='Mahalanobis'", sliderInput("o_p","Chi-square cutoff",.95,.999,.999,.001)),
         conditionalPanel("input.o_method!='Mahalanobis'", sliderInput("o_k","Threshold k",1,5,3,.1)),
         sliderInput("o_yr","Years",1964,2014,c(1964,2014),sep=""), downloadButton("o_dl","Download outliers")),
    mainPanel(width=9, uiOutput("o_msg"), tabsetPanel(
      tabPanel("Timeline", plotlyOutput("o_time")),
      tabPanel("Scatter (drag to select)", selectInput("o_y","Y axis",VARS,"qair_g_kg"), plotlyOutput("o_scat"), DTOutput("o_sel")),
      tabPanel("Boxplot by month", plotlyOutput("o_box")),
      tabPanel("All flagged days", DTOutput("o_tab")))))))

ga2_server <- function(input, output, session, dat) {
  # ---- Tab 5: Tests & ANOVA ----
  adat <- reactive({ g <- input$a_grp
    a <- aggregate(list(y=dat[[input$a_var]]), list(year=dat$year, season=dat$season), mean)
    if (g!="season") a <- aggregate(list(y=a$y), list(year=a$year), FUN=mean)
    a$g <- factor(switch(g, season=a$season, decade=paste0(10*(a$year%/%10),"s"), enso=enso(a$year))); a })
  output$a_plot <- renderPlotly(plot_ly(adat(), x=~g, y=~y, color=~g, colors=PAL, type="box", boxpoints="all", text=~year) %>%
    layout(showlegend=FALSE, xaxis=list(title=""), yaxis=list(title=names(VARS)[VARS==input$a_var])))
  output$a_tab <- renderTable({ a <- adat(); s <- summary(aov(y~g,a))[[1]]; w <- oneway.test(y~g,a); kw <- kruskal.test(y~g,a)
    r <- data.frame(Test=c("One-way ANOVA","Welch ANOVA","Kruskal-Wallis"), Statistic=c(s$`F value`[1],w$statistic,kw$statistic),
      df=c(paste(s$Df,collapse=", "), paste(round(w$parameter,1),collapse=", "), kw$parameter), p=c(s$`Pr(>F)`[1],w$p.value,kw$p.value))
    r$p <- format.pval(r$p,3,eps=1e-16); r })
  output$a_msg <- renderUI({ a <- adat(); s <- summary(aov(y~g,a))[[1]]; fit <- aov(y~g,a)
    div(class="alert alert-info", sprintf("H0: all group means are equal. p = %s, eta-squared = %.3f. Shapiro (residuals) p = %s; Bartlett (equal variance) p = %s.",
      format.pval(s$`Pr(>F)`[1],3), s$`Sum Sq`[1]/sum(s$`Sum Sq`), format.pval(shapiro.test(resid(fit))$p.value,3), format.pval(bartlett.test(y~g,a)$p.value,3))) })
  output$a_tuk <- renderDT({ t <- as.data.frame(TukeyHSD(aov(y~g,adat()))$g); datatable(signif(t,4), options=list(dom="tp")) })

  # ---- Tab 6: GLM (modular engine in R/glm_engine.R + R/mod_glm.R) ----
  glm_eng <- mod_glm_server("glm", dat)

  # ---- Tab 7: Outliers ----
  od <- reactive({ d <- flag_outliers(dat, input$o_var, input$o_method, input$o_k, input$o_p)
    d[d$year>=input$o_yr[1] & d$year<=input$o_yr[2],] })
  out <- reactive({ o <- od()[od()$flag,]; o[order(-abs(o$score)), c("date","season","enso",unname(VARS),"score")] })
  output$o_msg <- renderUI(div(class="alert alert-warning", sprintf("%d of %d days flagged (%.2f%%). Scores are relative to the same calendar month.", nrow(out()), nrow(od()), 100*nrow(out())/nrow(od()))))
  gg <- function(p) ggplotly(p + theme_minimal(base_size=12))
  output$o_time <- renderPlotly({ d <- od(); v <- input$o_var
    gg(ggplot(d, aes(date, .data[[v]])) + geom_line(colour="grey70", linewidth=.2) +
       geom_point(data=d[d$flag,], aes(colour=enso), size=1.2) + scale_colour_manual(values=c("El Nino onset"=PAL[5],"La Nina"=PAL[1],Other="black")) +
       labs(x=NULL, y=names(VARS)[VARS==v], colour=NULL)) })
  output$o_scat <- renderPlotly({ d <- od()
    plot_ly(d, x=d[[input$o_var]], y=d[[input$o_y]], key=as.character(d$date), color=factor(d$flag,c(FALSE,TRUE),c("Normal","Outlier")),
            colors=c("#BBBBBB",PAL[5]), type="scattergl", mode="markers", source="sc") %>%
      layout(dragmode="select", xaxis=list(title=input$o_var), yaxis=list(title=input$o_y)) %>% event_register("plotly_selected") })
  output$o_sel <- renderDT({ s <- event_data("plotly_selected", source="sc"); validate(need(length(s$key)>0,"Drag a box on the plot to list those days."))
    datatable(od()[as.character(od()$date) %in% s$key, c("date","season",unname(VARS),"score")]) })
  output$o_box <- renderPlotly(plot_ly(od(), x=~factor(month.abb[month],month.abb), y=od()[[input$o_var]], type="box", color=I(PAL[1])) %>% layout(xaxis=list(title=""), yaxis=list(title=input$o_var)))
  output$o_tab <- renderDT(datatable(out(), filter="top", rownames=FALSE))
  output$o_dl <- downloadHandler("outliers.csv", function(f) write.csv(out(), f, row.names=FALSE))
}
