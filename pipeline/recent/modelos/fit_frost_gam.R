# Fit each GAM strictly on eligible training rows. Calibration is separate.
args <- commandArgs(trailingOnly = TRUE)
panel <- read.csv(args[1], stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(panel$row_id))
suppressPackageStartupMessages(library(mgcv))
set.seed(60091)

terms <- c("s(tmin_lag0, bs='cr', k=8)", paste0("tmin_lag", 1:12),
           "s(history_mean, bs='cr', k=8)", "s(history_sd, bs='cr', k=6)",
           "season_sin", "season_cos")
old_test <- panel$split == "test" & panel$target_date < "2016-01-01"
old_sites <- sort(unique(panel$station[old_test]))
new_sites <- sort(setdiff(unique(panel$station[panel$split == "test"]), old_sites))
stations <- c(old_sites, new_sites)
all_forecasts <- list()
audit <- list()
for (site in c("ALL", stations)) {
    temporal <- site == "ALL"
    eligible <- temporal | panel$station != site
    train <- panel[panel$split == "train" & eligible, ]
    cal <- panel[panel$split == "calibration" & eligible, ]
    test <- panel[panel$split == "test" & (temporal | panel$station == site), ]
    stopifnot(max(train$target_date) < min(cal$origin_date),
              max(cal$target_date) < min(test$origin_date))
    if (!temporal) stopifnot(!site %in% c(train$station, cal$station))
    if (temporal) {
        train$site_id <- factor(train$station)
        cal$site_id <- factor(cal$station, levels=levels(train$site_id))
        test$site_id <- factor(test$station, levels=levels(train$site_id))
        stopifnot(!anyNA(cal$site_id), !anyNA(test$site_id))
    }
    spec <- reformulate(if (temporal) c(terms, "site_id") else terms, response="y")
    model <- bam(spec, data=train, family=gaussian(), method="fREML", discrete=TRUE,
                 nthreads=1)
    if (!isTRUE(model$converged)) stop("GAM did not converge")
    inputs <- setdiff(names(test), "y")
    residual <- cal$y - predict(model, newdata=cal[inputs])
    # predict.bam discretizes its prediction batch. Preserve the original
    # historical batch, fold order and random state when adding a new batch.
    historical <- test$target_date < "2016-01-01"
    raw <- numeric(nrow(test))
    if (any(historical)) {
        raw[historical] <- as.numeric(predict(model, newdata=test[historical,inputs,drop=FALSE]))
    }
    if (any(!historical)) {
        previous_seed <- .Random.seed
        raw[!historical] <- as.numeric(predict(model, newdata=test[!historical,inputs,drop=FALSE],
                                               discrete=FALSE))
        .Random.seed <- previous_seed
    }
    stopifnot(all(is.finite(c(raw, residual))))
    all_forecasts[[site]] <- data.frame(row_id=test$row_id, fold=site,
        raw_point_c=raw, adjustment=mean(residual), sigma_c=max(sd(residual), 0.1))
    audit[[site]] <- data.frame(fold=site, fit_rows=nrow(train), calibration_rows=nrow(cal),
        test_rows=nrow(test), fit_target_end=max(train$target_date),
        calibration_target_end=max(cal$target_date), first_test_origin=min(test$origin_date),
        fit_stations=paste(sort(unique(train$station)), collapse="|"),
        calibration_stations=paste(sort(unique(cal$station)), collapse="|"),
        edf=sum(model$edf), R_version=as.character(getRversion()),
        mgcv_version=as.character(packageVersion("mgcv")))
}
write.csv(do.call(rbind, all_forecasts),args[2],row.names=FALSE)
write.csv(do.call(rbind, audit),args[3],row.names=FALSE)
