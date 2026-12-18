
# INCUCYTE ANALYSIS 
# Read Data from supplemental Table 3

needed_packages <- c('readxl', 'dplyr', 'tidyr', 'ggplot2', 'patchwork')
missing_packages <- needed_packages[!vapply(needed_packages, requireNamespace,
                                            quietly = TRUE, FUN.VALUE = logical(1))]
if (length(missing_packages)) stop(
  'Install the required packages first:\ninstall.packages(c(',
  paste(sprintf('"%s"', missing_packages), collapse = ', '), '))', call. = FALSE)

CONDITIONS <- c('Control', 'ED', 'SDS')
MEDIA <- c('Standard glucose', 'Low glucose', 'Low glucose + glutamine',
           'NAC', 'Niacin', 'Glutathione')
METRICS <- c('Confluence', 'Nuclei count')
COLORS <- c(Control = 'darkolivegreen', ED = 'orange2', SDS = 'plum3')
COMPARISONS <- data.frame(
  Reference = c('Standard glucose', 'Standard glucose', 'Standard glucose', 'Low glucose'),
  Treatment = c('NAC', 'Niacin', 'Glutathione', 'Low glucose + glutamine'),
  stringsAsFactors = FALSE
)


#  INPUT, VALIDATION, AND WELL-LEVEL DATA


read_supplement <- function(path) {
  if (!file.exists(path)) stop('Workbook not found: ', path, call. = FALSE)
  sheets <- readxl::excel_sheets(path)
  if (!'Well_data' %in% sheets) stop('Missing required sheet: Well_data', call. = FALSE)
  raw <- readxl::read_excel(path, sheet = 'Well_data', .name_repair = 'minimal')
  required <- c('Condition', 'Patient', 'Media', 'Set', 'Replicate',
                'Well', 'Timepoint_h', 'Norm.Confluence', 'Norm.Counts')
  absent <- setdiff(required, names(raw))
  if (length(absent)) stop('Missing Well_data columns: ',
                           paste(absent, collapse = ', '), call. = FALSE)
  

  to_numeric <- function(x, nm) {
    out <- suppressWarnings(as.numeric(gsub(',', '.', as.character(x), fixed = TRUE)))
    if (any(!is.na(x) & nzchar(trimws(as.character(x))) & is.na(out)))
      stop('Non-numeric values in column ', nm, call. = FALSE)
    out
  }
  raw$Timepoint_h <- to_numeric(raw$Timepoint_h, 'Timepoint_h')
  raw$`Norm.Confluence` <- to_numeric(raw$`Norm.Confluence`, 'Norm.Confluence')
  raw$`Norm.Counts` <- to_numeric(raw$`Norm.Counts`, 'Norm.Counts')
  raw$Set <- to_numeric(raw$Set, 'Set')
  raw$Condition <- trimws(as.character(raw$Condition))
  raw$Condition[raw$Condition %in% c('CTRL', 'C', 'HC')] <- 'Control'
  raw$Patient <- trimws(as.character(raw$Patient))
  raw$Media <- trimws(as.character(raw$Media))
  raw$Well <- trimws(as.character(raw$Well))
  
  if (any(!raw$Condition %in% CONDITIONS))
    stop('Unknown conditions: ', paste(setdiff(raw$Condition, CONDITIONS), collapse = ', '))
  if (any(!raw$Media %in% MEDIA))
    stop('Unknown media: ', paste(setdiff(raw$Media, MEDIA), collapse = ', '))
  if (anyNA(raw[c('Condition', 'Patient', 'Media', 'Set', 'Well', 'Timepoint_h')]))
    stop('Missing well identifiers or time points in Well_data', call. = FALSE)
  if (any(raw$Timepoint_h < 0 | raw$Timepoint_h > 72))
    stop('Unexpected time outside 0-72 h. Inspect the exported workbook.', call. = FALSE)
  if (anyDuplicated(raw[c('Condition', 'Patient', 'Media', 'Set', 'Well', 'Timepoint_h')]))
    stop('Duplicate condition/patient/medium/set/well/time rows.', call. = FALSE)
  if (!any(raw$Timepoint_h == 72)) stop('72-hour endpoints not found.', call. = FALSE)
  if (any(!is.finite(raw$`Norm.Confluence`) & !is.na(raw$`Norm.Confluence`)) ||
      any(!is.finite(raw$`Norm.Counts`) & !is.na(raw$`Norm.Counts`)))
    stop('Non-finite measurement found.', call. = FALSE)
  

  raw <- dplyr::mutate(raw,
                       SeriesID = paste(Condition, Patient, Media, Set, Well, sep = '::'))
  well_long <- raw |>
    tidyr::pivot_longer(cols=dplyr::all_of(c('Norm.Confluence', 'Norm.Counts')),
                        names_to = 'Metric', values_to = 'Value') |>
    dplyr::mutate(Metric = dplyr::recode(Metric,
                                         'Norm.Confluence' = 'Confluence', 'Norm.Counts' = 'Nuclei count')) |>
    dplyr::filter(is.finite(Value)) |>
    dplyr::mutate(
      Condition = factor(Condition, levels = CONDITIONS),
      Media = factor(Media, levels = MEDIA),
      Metric = factor(Metric, levels = METRICS)
    )
  if (!nrow(well_long)) stop('Workbook contains no numeric well observations.')
  message('Loaded ', dplyr::n_distinct(well_long$SeriesID), ' retained wells and ',
          nrow(well_long), ' usable well/readout/time measurements.')
  message('Readout-specific missing observations: confluence=',
          sum(is.na(raw$`Norm.Confluence`)), '; nuclei=',
          sum(is.na(raw$`Norm.Counts`)), '.')
  
  list(raw = raw, wells = well_long, sheets = sheets, path = path)
}

# MEAN, SD, SEM ( TECHNICAL-WELL SUMMARY)


summarise_wells <- function(wells, patient_level = FALSE) {
  group_columns <- c('Condition', if (patient_level) 'Patient',
                     'Media', 'Metric', 'Timepoint_h')
  wells |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_columns))) |>
    dplyr::summarise(
      n_wells = dplyr::n_distinct(SeriesID),
      n_patients = dplyr::n_distinct(Patient),
      Mean = mean(Value),
      SD = if (dplyr::n() >= 2L) stats::sd(Value) else NA_real_,
      .groups = 'drop'
    ) |>
    dplyr::mutate(SEM = SD/sqrt(n_wells),
                  Lower = Mean - SEM, Upper = Mean + SEM) |>
    dplyr::arrange(Condition, Media, Metric, Timepoint_h)
}


# 72-H ANOVA + UNADJUSTED FISHER LSD FAMILIES


fisher_family <- function(dat, group_column, pairs, family, condition, medium, metric) {
  z <- dat |>
    dplyr::transmute(Group = as.character(.data[[group_column]]), Value = Value) |>
    dplyr::filter(is.finite(Value), !is.na(Group))
  if (dplyr::n_distinct(z$Group) < 2L) return(NULL)
  z$Group <- factor(z$Group)
  fit <- tryCatch(stats::lm(Value ~ Group, data = z), error = function(e) NULL)
  if (is.null(fit) || stats::df.residual(fit) <= 0) return(NULL)
  residual_df <- stats::df.residual(fit)
  omnibus <- suppressWarnings(as.numeric(stats::anova(fit)[1, 'Pr(>F)']))
  mse <- sum(stats::residuals(fit)^2)/residual_df
  
  out <- lapply(pairs, function(pair) {
    x <- z$Value[as.character(z$Group) == pair[1]]
    y <- z$Value[as.character(z$Group) == pair[2]]
    if (!length(x) || !length(y)) return(NULL)
    se <- sqrt(mse * (1/length(x) + 1/length(y)))
    t_stat <- if (is.finite(se) && se > 0) (mean(x)-mean(y))/se else NA_real_
    p <- if (is.finite(t_stat)) 2*stats::pt(-abs(t_stat), df = residual_df) else NA_real_
    data.frame(
      Test_family = family, Condition = condition, Media = medium,
      Comparison = paste(pair[1], 'vs', pair[2]), Metric = metric,
      Timepoint_h = 72,
      Group_x = pair[1], Group_y = pair[2],
      n_x = length(x), n_y = length(y),
      mean_x = mean(x), mean_y = mean(y),
      t_statistic = t_stat, df = residual_df,
      ANOVA_p = omnibus, Fisher_LSD_p = p,
      Significant = if (is.finite(omnibus) && is.finite(p) &&
                        omnibus < .05 && p < .05) 'Yes' else 'No',
      stringsAsFactors = FALSE
    )
  })
  dplyr::bind_rows(out)
}

recompute_stats <- function(wells) {
  endpoints <- wells |> dplyr::filter(Timepoint_h == 72)
  rows <- list()
  j <- 0L
  for (metric in METRICS) for (med in MEDIA) {
    z <- endpoints |> dplyr::filter(Metric == metric, Media == med)
    x <- fisher_family(z, 'Condition',
                       list(c('Control','ED'), c('Control','SDS'), c('ED','SDS')),
                       'Between conditions', 'All', med, metric)
    if (!is.null(x)) { j <- j+1L; rows[[j]] <- x }
  }
  for (condition in CONDITIONS) for (metric in METRICS) {
    high <- endpoints |>
      dplyr::filter(Condition == condition, Metric == metric,
                    Media %in% c('Standard glucose','NAC','Niacin','Glutathione'))
    x <- fisher_family(high, 'Media',
                       list(c('Standard glucose','NAC'), c('Standard glucose','Niacin'),
                            c('Standard glucose','Glutathione')),
                       'Within condition - supplements', condition, 'Standard glucose + supplements', metric)
    if (!is.null(x)) { j <- j+1L; rows[[j]] <- x }
    low <- endpoints |>
      dplyr::filter(Condition == condition, Metric == metric,
                    Media %in% c('Low glucose','Low glucose + glutamine'))
    x <- fisher_family(low, 'Media',
                       list(c('Low glucose','Low glucose + glutamine')),
                       'Within condition - low glucose', condition, 'Low glucose + glutamine', metric)
    if (!is.null(x)) { j <- j+1L; rows[[j]] <- x }
  }
  dplyr::bind_rows(rows) |>
    dplyr::arrange(Test_family, Media, Condition, Metric, Comparison)
}


patient_sensitivity <- function(patient_summary) {
  z <- patient_summary |> dplyr::filter(Timepoint_h == 72, is.finite(Mean))
  out <- list()
  k <- 0L
  for (metric in METRICS) for (medium in MEDIA) {
    for (disease in c('ED','SDS')) {
      x <- z$Mean[z$Metric==metric & z$Media==medium & z$Condition=='Control']
      y <- z$Mean[z$Metric==metric & z$Media==medium & z$Condition==disease]
      p <- if (length(x)>=2 && length(y)>=2 && stats::sd(x)>0 && stats::sd(y)>0)
        tryCatch(stats::t.test(x,y)$p.value, error=function(e) NA_real_) else NA_real_
      k <- k+1L
      out[[k]] <- data.frame(Type='Between conditions (patient Welch)',
                             Condition=disease, Reference='Control', Treatment=disease, Medium=medium,
                             Metric=metric, n_patients_ref=length(x), n_patients_trt=length(y),
                             p_value=p)
    }
  }
  for (condition in CONDITIONS) for (metric in METRICS) {
    for (i in seq_len(nrow(COMPARISONS))) {
      reference <- COMPARISONS$Reference[i]
      treatment <- COMPARISONS$Treatment[i]
      wide <- z |>
        dplyr::filter(Condition==condition, Metric==metric,
                      Media %in% c(reference,treatment)) |>
        dplyr::mutate(Media=as.character(Media)) |>
        dplyr::select(Patient, Media, Mean) |>
        tidyr::pivot_wider(names_from=Media, values_from=Mean)
      if (!all(c(reference,treatment) %in% names(wide))) next
      paired <- wide |> dplyr::filter(is.finite(.data[[reference]]),
                                      is.finite(.data[[treatment]]))
      diffs <- paired[[treatment]]-paired[[reference]]
      p <- if (length(diffs)>=2 && is.finite(stats::sd(diffs)) && stats::sd(diffs)>0)
        tryCatch(stats::t.test(diffs, mu=0)$p.value, error=function(e) NA_real_) else NA_real_
      k <- k+1L
      out[[k]] <- data.frame(Type='Within condition (patient paired means)',
                             Condition=condition, Reference=reference, Treatment=treatment, Medium=treatment,
                             Metric=metric, n_patients_ref=nrow(paired), n_patients_trt=nrow(paired),
                             p_value=p)
    }
  }
  dplyr::bind_rows(out)
}

compare_exported_stats <- function(path, sheets, recomputed) {
  if (!'Statistics_72h' %in% sheets) return(NULL)
  published <- readxl::read_excel(path, sheet='Statistics_72h')
  columns <- c('Test_family','Condition','Metric','Timepoint_h',
               'Group_x','Group_y','n_x','n_y','ANOVA_p','Fisher_LSD_p')
  if(!all(columns %in% names(published))) {
    warning('Cannot compare original statistics: unexpected Statistics_72h columns.')
    return(NULL)
  }
  normalize_groups <- function(z) {
    z$Group_x[z$Group_x=='CTRL'] <- 'Control'
    z$Group_y[z$Group_y=='CTRL'] <- 'Control'
    z
  }
  a <- normalize_groups(as.data.frame(published)[,columns])
  b <- normalize_groups(as.data.frame(recomputed)[,columns])
  key <- c('Test_family','Condition','Metric','Timepoint_h','Group_x','Group_y')
  check <- dplyr::full_join(a,b,by=key,suffix=c('_export','_recomputed'))
  compared <- !is.na(check$ANOVA_p_export) & !is.na(check$ANOVA_p_recomputed)
  check$Status <- 'Missing in one table'
  check$Status[compared] <- 'OK'
  unequal <- compared & (
    check$n_x_export!=check$n_x_recomputed |
      check$n_y_export!=check$n_y_recomputed |
      abs(check$ANOVA_p_export-check$ANOVA_p_recomputed)>1e-7 |
      abs(check$Fisher_LSD_p_export-check$Fisher_LSD_p_recomputed)>1e-7)
  check$Status[which(unequal %in% TRUE)] <- 'Mismatch'
  if(any(check$Status!='OK')) warning(
    'Some supplemental statistics differ from recomputed results. ',
    'Inspect results/tables/Statistics_consistency_check.csv')
  check
}

#  SEM + 72h ANNOTATIONS

figure_theme <- function(stacked=FALSE) {
  ggplot2::theme_classic(base_size=18) +
    ggplot2::theme(
      plot.title=ggplot2::element_text(size=21,face='bold',hjust=.5,margin=ggplot2::margin(b=6)),
      plot.subtitle=ggplot2::element_blank(),
      axis.title=ggplot2::element_text(size=19),
      axis.text=ggplot2::element_text(size=16),
      legend.title=ggplot2::element_blank(),
      legend.text=ggplot2::element_text(size=16),
      legend.position='bottom',
      strip.text=ggplot2::element_text(size=if(stacked) 17 else 18,face='bold'),
      strip.background=ggplot2::element_rect(fill='white', color='grey50'),
      panel.spacing=grid::unit(0.35,'lines'),
      plot.margin=ggplot2::margin(10,12,10,12),
      axis.line=ggplot2::element_line(linewidth=.7),
      axis.ticks=ggplot2::element_line(linewidth=.6)
    )
}

format_p <- function(p) {
  vapply(p, function(x) {
    if (!is.finite(x)) return(NA_character_)
    if (x < 0.0001) return('p < 0.0001')
    paste0('p = ', formatC(x, format='f', digits=4))
  }, character(1))
}

# LOESS changes only displayed lines, never observed points, SEM or p-values.
add_smooth <- function(dat, groups, smooth=TRUE, span=.55, signed=FALSE) {
  dat |>
    dplyr::group_by(dplyr::across(dplyr::all_of(groups))) |>
    dplyr::group_modify(function(chunk, key) {
      chunk <- chunk[order(chunk$Timepoint_h),,drop=FALSE]
      values <- chunk$Mean
      if (smooth && nrow(chunk)>=5 && dplyr::n_distinct(chunk$Timepoint_h)>=5) {
        fitted <- tryCatch(suppressWarnings(stats::loess(
          Mean ~ Timepoint_h, data=chunk, span=span, degree=1,
          family='symmetric',control=stats::loess.control(surface='direct'))),
          error=function(e) NULL)
        if (!is.null(fitted)) {
          pred <- tryCatch(suppressWarnings(as.numeric(stats::predict(fitted, newdata=chunk))),
                           error=function(e) rep(NA_real_,nrow(chunk)))
          values[is.finite(pred)] <- pred[is.finite(pred)]
        }
      }
      if (!signed) values <- pmax(values,0)
      values[chunk$Timepoint_h==0] <- chunk$Mean[chunk$Timepoint_h==0]
      chunk$DisplayMean <- values
      chunk
    }) |>
    dplyr::ungroup()
}

panel_range <- function(dat, metric, signed=FALSE) {
  values <- c(dat$Mean,dat$Lower,dat$Upper)
  values <- values[is.finite(values)]
  if (!length(values)) return(c(-.1,1.1))
  if (signed) {
    observed <- range(c(0,values))
    span <- max(diff(observed),.2)
    c(observed[1]-.20*span, observed[2]+.22*span)
  } else {
    floor <- .75
    ceiling <- if(metric=='Confluence') 4.5 else 7
    observed <- range(c(floor,ceiling,values))
    span <- diff(observed)
    c(observed[1],observed[2]+.08*span)
  }
}

annotation_positions <- function(y_limits, signed=FALSE) {
  height <- diff(y_limits)
  list(top=y_limits[2]-.06*height,
       bottom=y_limits[1]+.045*height,
       step=.055*height)
}

# Two rows/metrics are combined with separate axes to prevent clipping.
combine_metrics <- function(left,right,title,stacked=FALSE) {
  widths <- c(1,1)
  p <- (left + right + patchwork::plot_layout(ncol=2,widths=widths,guides='collect')) +
    patchwork::plot_annotation(
      title=title,
      theme=ggplot2::theme(
        plot.title=ggplot2::element_text(size=24,face='bold',hjust=.5,
                                         margin=ggplot2::margin(b=12))))
  p & ggplot2::theme(legend.position='bottom')
}

# Count and p-value annotation builders; positions are independent of smoothing.
add_n_labels <- function(p, lab, yrange, stacked=FALSE, color='Condition') {
  if (is.null(lab) || !nrow(lab)) return(p)
  pos <- annotation_positions(yrange)
  if (stacked) {
    lab$label_y <- pos$top
  } else {
    lab$row <- match(as.character(lab$Condition),CONDITIONS)
    lab$label_y <- pos$top-(lab$row-1)*pos$step
  }
  p + ggplot2::geom_text(data=lab,
                         ggplot2::aes(x=0, y=label_y, label=Label, color=.data[[color]]),
                         inherit.aes=FALSE,hjust=0,fontface='bold',size=5.0,show.legend=FALSE)
}

add_p_labels <- function(p, lab, yrange, stacked=FALSE) {
  if (is.null(lab) || !nrow(lab)) return(p)
  pos <- annotation_positions(yrange)
  lab <- lab |> dplyr::filter(!is.na(Label))
  if (!nrow(lab)) return(p)
  if (stacked) {
    lab$label_y <- pos$bottom
  } else {
    lab$row <- seq_len(nrow(lab))
    lab$label_y <- pos$bottom+(lab$row-1)*pos$step
  }
  p + ggplot2::geom_text(data=lab,
                         ggplot2::aes(x=72, y=label_y, label=Label,color=Condition),
                         inherit.aes=FALSE,hjust=1,fontface='bold',size=4.8,show.legend=FALSE)
}


# CONDITION SUMMARY: MEDIUM, ALL GROUPS OR STACKED GROUPS

medium_panel <- function(group_summary, stats72, medium, metric, stacked=FALSE,
                         smooth=TRUE) {
  d <- group_summary |> dplyr::filter(Media==medium, Metric==metric)
  if (!nrow(d)) return(ggplot2::ggplot()+ggplot2::theme_void())
  d <- add_smooth(d,c('Condition','Media','Metric'),smooth=smooth)
  yr <- panel_range(d,metric)
  p <- ggplot2::ggplot(d,ggplot2::aes(x=Timepoint_h,group=Condition,color=Condition)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin=Lower,ymax=Upper,fill=Condition),
                         alpha=.15,color=NA,na.rm=TRUE)+
    ggplot2::geom_line(ggplot2::aes(y=DisplayMean),linewidth=1.25,na.rm=TRUE)+
    ggplot2::geom_point(ggplot2::aes(y=Mean),size=2,na.rm=TRUE)
  nlab <- d |> dplyr::filter(Timepoint_h==72) |>
    dplyr::mutate(Label=if(stacked) paste0('n=',n_wells) else
      paste0(as.character(Condition),' n=',n_wells))
  p <- add_n_labels(p,nlab,yr,stacked)
  
  st <- stats72 |>
    dplyr::filter(Test_family=='Between conditions',Media==medium,
                  Metric==metric, Significant=='Yes',Group_x=='Control',
                  Group_y %in% c('ED','SDS')) |>
    dplyr::mutate(Condition=factor(Group_y,levels=CONDITIONS),
                  Label=if(stacked) format_p(Fisher_LSD_p) else
                    paste(Group_y,format_p(Fisher_LSD_p)))
  p <- add_p_labels(p,st,yr,stacked)
  p <- p + ggplot2::scale_color_manual(values=COLORS,drop=FALSE) +
    ggplot2::scale_fill_manual(values=COLORS,drop=FALSE) +
    ggplot2::scale_x_continuous(breaks=seq(0,72,12)) +
    ggplot2::coord_cartesian(xlim=c(0,72),ylim=yr,clip='off') +
    ggplot2::labs(title=metric,x='Time (h)',y='Normalized value (0 h = 1)') +
    figure_theme(stacked)
  if (stacked) p <- p + ggplot2::facet_grid(Condition~.,drop=TRUE) +
    ggplot2::theme(legend.position='none')
  p
}

plot_medium <- function(group_summary,stats72,medium,stacked=FALSE) {
  combine_metrics(
    medium_panel(group_summary,stats72,medium,'Confluence',stacked),
    medium_panel(group_summary,stats72,medium,'Nuclei count',stacked),
    medium,stacked
  )
}


#  REFERENCE VS SUPPLEMENT: SOLID BASELINE / DOTTED TREATMENT

treatment_panel <- function(group_summary,stats72,reference,treatment,metric,
                            stacked=TRUE,smooth=TRUE) {
  d <- group_summary |>
    dplyr::filter(Media %in% c(reference,treatment),Metric==metric) |>
    dplyr::mutate(MediumLine=factor(as.character(Media),levels=c(reference,treatment)))
  if (!nrow(d)) return(ggplot2::ggplot()+ggplot2::theme_void())
  d <- add_smooth(d,c('Condition','Media','Metric'),smooth=smooth)
  yr <- panel_range(d,metric)
  p <- ggplot2::ggplot(d,ggplot2::aes(x=Timepoint_h,
                                      group=interaction(Condition,MediumLine),color=Condition)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin=Lower,ymax=Upper,fill=Condition),
                         alpha=.10,color=NA,na.rm=TRUE)+
    ggplot2::geom_line(ggplot2::aes(y=DisplayMean,linetype=MediumLine),
                       linewidth=1.35,na.rm=TRUE)+
    ggplot2::geom_point(ggplot2::aes(y=Mean,shape=MediumLine),size=1.7,na.rm=TRUE)
  
  counts <- d |> dplyr::filter(Timepoint_h==72) |>
    dplyr::select(Condition,Media,n_wells) |>
    dplyr::mutate(Media=as.character(Media)) |>
    tidyr::pivot_wider(names_from=Media,values_from=n_wells)
  if (!reference %in% names(counts)) counts[[reference]] <- NA_integer_
  if (!treatment %in% names(counts)) counts[[treatment]] <- NA_integer_
  nlab <- counts |> dplyr::mutate(Label=paste0(if(stacked) '' else paste0(Condition,' '),
                                               'n=',.data[[treatment]],'/',.data[[reference]]))
  p <- add_n_labels(p,nlab,yr,stacked)
  st <- stats72 |> dplyr::filter(Test_family!='Between conditions',
                                 Condition %in% CONDITIONS,Metric==metric,Group_x==reference,
                                 Group_y==treatment,Significant=='Yes') |>
    dplyr::mutate(Condition=factor(Condition,levels=CONDITIONS),
                  Label=if(stacked) format_p(Fisher_LSD_p) else
                    paste(Condition,format_p(Fisher_LSD_p)))
  p <- add_p_labels(p,st,yr,stacked)
  p <- p +
    ggplot2::scale_color_manual(values=COLORS,drop=FALSE) +
    ggplot2::scale_fill_manual(values=COLORS,drop=FALSE) +
    ggplot2::scale_linetype_manual(values=c('solid','dotted'),breaks=c(reference,treatment))+
    ggplot2::scale_shape_manual(values=c(16,16),breaks=c(reference,treatment))+
    ggplot2::scale_x_continuous(breaks=seq(0,72,12))+
    ggplot2::coord_cartesian(xlim=c(0,72),ylim=yr,clip='off')+
    ggplot2::labs(title=metric,x='Time (h)',y='Normalized value (0 h = 1)')+
    figure_theme(stacked)+ggplot2::guides(shape='none',fill='none')
  if(stacked) p <- p +ggplot2::facet_grid(Condition~.,drop=TRUE)+
    ggplot2::guides(color='none')
  p
}

plot_treatment <- function(group_summary,stats72,reference,treatment,stacked=TRUE) {
  label <- paste(reference,'+',if(treatment=='Low glucose + glutamine') 'glutamine' else treatment)
  if(reference=='Low glucose') label <- 'Low glucose + glutamine'
  combine_metrics(
    treatment_panel(group_summary,stats72,reference,treatment,'Confluence',stacked),
    treatment_panel(group_summary,stats72,reference,treatment,'Nuclei count',stacked),
    label,stacked
  )
}


#PATIENT STACKS: SINGLE MEDIUM, OR REFERENCE + TREATMENT

patient_panel <- function(patient_summary,stats72,medium,condition,metric,
                          reference=NULL) {
  overlay <- !is.null(reference)
  choices <- if(overlay) c(reference,medium) else medium
  d <- patient_summary |>
    dplyr::filter(Condition==condition,Media %in% choices,Metric==metric)
  if(!nrow(d)) return(ggplot2::ggplot()+ggplot2::theme_void())
  d <- add_smooth(d,c('Patient','Media','Metric'),smooth=TRUE)
  d$MediumLine <- factor(as.character(d$Media),levels=choices)
  yr <- panel_range(d,metric)
  color <- COLORS[[condition]]
  
  p <- ggplot2::ggplot(d,ggplot2::aes(x=Timepoint_h,
                                      group=interaction(Patient,Media))) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin=Lower,ymax=Upper),
                         fill=color,alpha=.15,color=NA,na.rm=TRUE)
  if(overlay) {
    p <- p + ggplot2::geom_line(ggplot2::aes(y=DisplayMean,linetype=MediumLine),
                                color=color,linewidth=1.25,na.rm=TRUE)
  } else {
    p <- p + ggplot2::geom_line(ggplot2::aes(y=DisplayMean),
                                color=color,linewidth=1.25,na.rm=TRUE)
  }
  p <- p + ggplot2::geom_point(ggplot2::aes(y=Mean),
                               color=color,size=1.7,na.rm=TRUE)
  
  at72 <- d |> dplyr::filter(Timepoint_h==72) |>
    dplyr::select(Patient,Media,n_wells)
  if(overlay) {
    counts <- at72 |> dplyr::mutate(Media=as.character(Media)) |>
      tidyr::pivot_wider(names_from=Media, values_from=n_wells)
    if(!reference %in% names(counts)) counts[[reference]] <- NA_integer_
    if(!medium %in% names(counts)) counts[[medium]] <- NA_integer_
    counts$Label <- paste0('n=', counts[[medium]],'/',counts[[reference]])
  } else {
    counts <- at72 |> dplyr::mutate(Label=paste0('n=',n_wells))
  }
  pos <- annotation_positions(yr)
  if(nrow(counts)) {
    counts$y <- pos$top
    p <- p + ggplot2::geom_text(data=counts,
                                ggplot2::aes(x=0,y=y,label=Label),inherit.aes=FALSE,
                                hjust=0,color=color,size=4.7,fontface='bold')
  }
  
  # P-value on the last row is the CONDITION-LEVEL pooled-well test,

  if(overlay) {
    st <- stats72 |> dplyr::filter(Condition==condition,Metric==metric,
                                   Group_x==reference,Group_y==medium,Significant=='Yes')
    if(nrow(st)) {
      last_patient <- sort(unique(d$Patient))[length(unique(d$Patient))]
      p <- p + ggplot2::geom_text(
        data=data.frame(Patient=last_patient, label=paste0('Group ',format_p(st$Fisher_LSD_p[1])),
                        x=72,y=pos$bottom),
        ggplot2::aes(x=x,y=y,label=label),inherit.aes=FALSE,
        hjust=1,color=color,size=4.6,fontface='bold')
    }
  }
  p <- p + ggplot2::facet_grid(Patient~.,drop=TRUE) +
    ggplot2::scale_x_continuous(breaks=seq(0,72,12)) +
    ggplot2::coord_cartesian(xlim=c(0,72),ylim=yr,clip='off') +
    ggplot2::labs(title=metric,x='Time (h)',y='Normalized value (0 h = 1)')+
    figure_theme(stacked=TRUE)+
    ggplot2::theme(legend.position=if(overlay) 'bottom' else 'none')
  if(overlay) p <- p + ggplot2::scale_linetype_manual(values=c('solid','dotted'))
  p
}

plot_patient_medium <- function(patient_summary,stats72,medium,condition) {
  combine_metrics(
    patient_panel(patient_summary,stats72,medium,condition,'Confluence'),
    patient_panel(patient_summary,stats72,medium,condition,'Nuclei count'),
    paste(condition,'—',medium),stacked=TRUE
  )
}

plot_patient_treatment <- function(patient_summary,stats72,reference,treatment,condition) {
  title <- if(reference=='Low glucose') 'Low glucose + glutamine' else
    paste('Standard glucose +',treatment)
  combine_metrics(
    patient_panel(patient_summary,stats72,treatment,condition,'Confluence',reference),
    patient_panel(patient_summary,stats72,treatment,condition,'Nuclei count',reference),
    paste(condition,'—',title),stacked=TRUE
  )
}



  
  notes <- c(
    'Input: well-level data in the supplemental Excel Well_data tab.',
    'Condition and patient mean +/- SEM are calculated across retained technical wells.',
    'At 72h, wells are observations for one-way ANOVA +  Fisher LSD.',
    'Families: (1) Control/ED/SDS per medium; (2) Standard glucose/NAC/Niacin/GSH within condition; (3) Low glucose vs Low glucose + glutamine within condition.',
    'Plot p-values shown only when omnibus ANOVA AND Fisher p are both <0.05.',
    'LOESS smoothing is display-only, not used for SEM, n, or p-values.',
    'Patient sensitivity tests are separate from the original technical-well ANOVA.'
  )
  writeLines(capture.output(utils::sessionInfo()),
             file.path(output_dir,'R_sessionInfo.txt'))
  message('Complete. Figures: ', normalizePath(figure_dir),
          '; tables: ',normalizePath(table_dir))
  invisible(list(wells=wells,group_summary=group_sum,patient_summary=patient_sum,
                 statistics=stats72,patient_sensitivity=patient_tests,matched=matched))
}
