# _Exercise Timing & Cardiometabolic Disease  |  All of Us Research Program_
outputs still shown inside chunks are from the OLD 17,077 run and are stale.


## Step 0: Load Libraries

Load all required packages.

```{r}
library(bigrquery)
library(dplyr)
library(lubridate)
library(stringr)
library(ggplot2)
```

## Step 1: Environment Setup

Pull workspace credentials from environment variables set automatically in the All of Us Researcher Workbench (Terra).

```{r}
cdr_dataset <- Sys.getenv("WORKSPACE_CDR")
billing_proj <- Sys.getenv("GOOGLE_PROJECT")
stopifnot(nzchar(cdr_dataset), nzchar(billing_proj))
message("CDR: ", cdr_dataset)
message("Project: ", billing_proj)
```

## Step 2: Query All Participants with Fitbit Data

Identify every person_id with any Fitbit data (HR or activity summary).

```{r}
sql_fitbit_all <- "
  SELECT DISTINCT person_id
  FROM (
    SELECT DISTINCT person_id FROM `heart_rate_minute_level`
    UNION DISTINCT
    SELECT DISTINCT person_id FROM `activity_summary`
  )
"

job_fitbit_all <- bq_dataset_query(cdr_dataset, sql_fitbit_all, billing = billing_proj)
fitbit_all <- bq_table_download(job_fitbit_all)
saveRDS(fitbit_all, "fitbit_all_participants.rds")
```

## Step 3: Count Total Fitbit Participants

Tally all participants and break out by data source overlap.

```{r}
message("Total participants with any Fitbit data: ", nrow(fitbit_all))

sql_fitbit_source <- "
  SELECT
    COUNTIF(has_hr = 1 AND has_act = 1)  AS both_hr_and_activity,
    COUNTIF(has_hr = 1 AND has_act = 0)  AS hr_only,
    COUNTIF(has_hr = 0 AND has_act = 1)  AS activity_only,
    COUNT(*)                              AS total
  FROM (
    SELECT person_id,
      MAX(CASE WHEN src = 'hr'       THEN 1 ELSE 0 END) AS has_hr,
      MAX(CASE WHEN src = 'activity' THEN 1 ELSE 0 END) AS has_act
    FROM (
      SELECT person_id, 'hr'       AS src FROM `heart_rate_minute_level`
      UNION DISTINCT
      SELECT person_id, 'activity' AS src FROM `activity_summary`
    )
    GROUP BY person_id
  )
"

job_fitbit_source <- bq_dataset_query(cdr_dataset, sql_fitbit_source, billing = billing_proj)
fitbit_source_counts <- bq_table_download(job_fitbit_source)
print(fitbit_source_counts)
```

**Output (3.30.26):**

```text
# A tibble: 1 x 4
  both_hr_and_activity hr_only activity_only total
                 <int>   <int>         <int> <int>
1                53602     126          5088 58816
```

## Step 5a: Plot — Distribution of Valid Days (Histogram) for All Fitbit

Histogram showing all 58,816 Fitbit participants. Histogram with one bar per day (binwidth = 1).

```{r}
ggplot(valid_days_all, aes(x = valid_days)) +
  geom_histogram(binwidth = 1, fill = '#2E75B6', color = '#2E75B6', alpha = 0.85) +
  geom_vline(xintercept = 30, linetype = 'dashed', color = 'red', linewidth = 0.8) +
  annotate('text', x = 33, y = Inf, label = '>= 30 days',
           hjust = 0, vjust = 1.5, color = 'red', size = 3.5) +
  scale_x_continuous(
    breaks = seq(0, 365, 1),
    labels = function(x) ifelse(x %% 30 == 0, as.character(x), '')
  ) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = 'Distribution of Valid Fitbit Days (First Year)',
    subtitle = 'N = 58,816 | Valid day: HR >= 600 min + steps >= 100',
    x = 'Number of valid days',
    y = 'Number of participants'
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())
```

## Step 5b: Plot — Participants Included at Each Valid Day Threshold (All Fitbit)

Reverse cumulative plot for all 58,816 Fitbit participants.

```{r}
threshold_df <- tibble(threshold = 0:365) %>%
  mutate(n_included = sapply(threshold, function(t) {
    sum(valid_days_all$valid_days >= t)
  }))

n_at_30 <- threshold_df %>% filter(threshold == 30) %>% pull(n_included)

ggplot(threshold_df, aes(x = threshold, y = n_included)) +
  geom_line(color = '#2E75B6', linewidth = 1) +
  geom_vline(xintercept = 30, linetype = 'dashed', color = 'red', linewidth = 0.8) +
  annotate('text', x = 33, y = max(threshold_df$n_included),
           label = paste0('>= 30 days\nn = ', scales::comma(n_at_30)),
           hjust = 0, vjust = 1, color = 'red', size = 3.5) +
  scale_x_continuous(
    breaks = seq(0, 365, 1),
    labels = function(x) ifelse(x %% 30 == 0, as.character(x), '')
  ) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = 'Participants Included at Each Valid Day Threshold (First Year)',
    subtitle = 'N = 58,816 | Valid day: HR >= 600 min + steps >= 100',
    x = 'Minimum valid days threshold',
    y = 'Number of participants included'
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())
```

## Step 6: Restrict to Participants with Linked EHR Data

Identify all participants with any record in the five core EHR tables, then intersect with the Fitbit cohort.

```{r}
sql_ehr_ids <- "
  SELECT DISTINCT person_id
  FROM (
    SELECT DISTINCT person_id FROM `condition_occurrence`
    UNION DISTINCT
    SELECT DISTINCT person_id FROM `procedure_occurrence`
    UNION DISTINCT
    SELECT DISTINCT person_id FROM `drug_exposure`
    UNION DISTINCT
    SELECT DISTINCT person_id FROM `measurement`
    UNION DISTINCT
    SELECT DISTINCT person_id FROM `visit_occurrence`
  )
"

job_ehr_ids <- bq_dataset_query(cdr_dataset, sql_ehr_ids, billing = billing_proj)
ehr_ids <- bq_table_download(job_ehr_ids)

fitbit_ehr <- fitbit_all %>%
  inner_join(ehr_ids, by = 'person_id')

message("Fitbit only:       ", nrow(fitbit_all))
message("Fitbit + EHR:      ", nrow(fitbit_ehr))
message("Dropped (no EHR):  ", nrow(fitbit_all) - nrow(fitbit_ehr))

saveRDS(fitbit_ehr, "fitbit_ehr_participants.rds")
```

**Output (3.30.26):**

```text
Fitbit only:       58816
Fitbit + EHR:      52533
Dropped (no EHR):  6283
```

## Step 6b: Restrict Valid Days Table to Fitbit + EHR Cohort

Filter the valid_days_all table to only the 52,533 participants with both Fitbit and EHR data.

```{r}
valid_days_ehr <- fitbit_ehr %>%
  left_join(valid_days_all, by = 'person_id') %>%
  mutate(valid_days = coalesce(valid_days, 0L))

saveRDS(valid_days_ehr, "valid_days_fitbit_ehr.rds")

message("Fitbit + EHR participants with >= 1 valid day:  ",
        sum(valid_days_ehr$valid_days >= 1))
message("Fitbit + EHR participants with >= 30 valid days: ",
        sum(valid_days_ehr$valid_days >= 30))
```

## Step 6c: Plot — Distribution of Valid Days (Histogram) for Fitbit + EHR

Histogram showing only the 52,533 Fitbit + EHR participants. Same structure as Step 5a, but using valid_days_ehr.

```{r}
ggplot(valid_days_ehr, aes(x = valid_days)) +
  geom_histogram(binwidth = 1, fill = '#2E75B6', color = '#2E75B6', alpha = 0.85) +
  geom_vline(xintercept = 30, linetype = 'dashed', color = 'red', linewidth = 0.8) +
  annotate('text', x = 33, y = Inf, label = '>= 30 days',
           hjust = 0, vjust = 1.5, color = 'red', size = 3.5) +
  scale_x_continuous(
    breaks = seq(0, 365, 1),
    labels = function(x) ifelse(x %% 30 == 0, as.character(x), '')
  ) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = 'Distribution of Valid Fitbit Days (First Year)',
    subtitle = 'N = 52,533 | Fitbit + EHR | Valid day: HR >= 600 min + steps >= 100',
    x = 'Number of valid days',
    y = 'Number of participants'
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())
```

## Step 6d: Plot — Participants Included at Each Valid Day Threshold (Fitbit + EHR)

Reverse cumulative plot for the 52,533 Fitbit + EHR participants. Same structure as Step 5b.

```{r}
threshold_df_ehr <- tibble(threshold = 0:365) %>%
  mutate(n_included = sapply(threshold, function(t) {
    sum(valid_days_ehr$valid_days >= t)
  }))

n_at_30_ehr <- threshold_df_ehr %>%
  filter(threshold == 30) %>%
  pull(n_included)

ggplot(threshold_df_ehr, aes(x = threshold, y = n_included)) +
  geom_line(color = '#2E75B6', linewidth = 1) +
  geom_vline(xintercept = 30, linetype = 'dashed', color = 'red', linewidth = 0.8) +
  annotate('text', x = 33, y = max(threshold_df_ehr$n_included),
           label = paste0('>= 30 days\nn = ', scales::comma(n_at_30_ehr)),
           hjust = 0, vjust = 1, color = 'red', size = 3.5) +
  scale_x_continuous(
    breaks = seq(0, 365, 1),
    labels = function(x) ifelse(x %% 30 == 0, as.character(x), '')
  ) +
  scale_y_continuous(labels = scales::comma) +
  labs(
    title = 'Participants Included at Each Valid Day Threshold (First Year)',
    subtitle = 'N = 52,533 | Fitbit + EHR | Valid day: HR >= 600 min + steps >= 100',
    x = 'Minimum valid days threshold',
    y = 'Number of participants included'
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())
Notes
```

Data flow: All 58,816 Fitbit → 52,533 Fitbit + EHR. Steps 5a–5b show the full Fitbit cohort. Steps 6c–6d show the same analyses restricted to the Fitbit + EHR cohort.

```{r}
Valid day definition: HR minutes >= 600 AND steps >= 100, consistent with the original analysis.
```

Working cohort: 52,533 participants with both Fitbit data and linked EHR records. This is the base for all downstream outcome ascertainment.

```{r}
Next steps: Apply minimum valid day threshold (e.g., >= 30 days), then define prevalent/incident outcomes using ICD codes anchored to observation start date.
```

## Step 7: Restrict to >= 30 Valid Days

```{r}
Filter the Fitbit + EHR cohort to only those with >= 30 valid days within their first year.
cohort_30d <- valid_days_ehr %>%
  filter(valid_days >= 30)

message("Fitbit + EHR cohort:           ", nrow(valid_days_ehr))
message("With >= 30 valid days:        ", nrow(cohort_30d))
message("Dropped (< 30 valid days):    ", nrow(valid_days_ehr) - nrow(cohort_30d))

saveRDS(cohort_30d, "cohort_30d.rds")
```

**Output (3.30.26):**

```text
Fitbit + EHR cohort:           52533
With >= 30 valid days:        33402
Dropped (< 30 valid days):    19131
FINAL ANALYTIC COHORT
Sample size: 33,402 participants (Fitbit + EHR + >= 30 valid days)
```

Data completeness: All cohort members have Fitbit data for the first year, linked EHR records, and sufficient device wear time.

Next steps: Define observation window start date, then ascertain prevalent and incident outcomes from EHR using ICD codes.

## Step 4: Count Valid Days per Participant — Using Age-Predicted Max HR

```{r}
Exercise definition: HR >= 60% of age-predicted max HR (Karvonen: 220 - age), for >= 15 consecutive minutes. Age is calculated from birth_year at the start of the observation window.
sql_valid_days <- "
  WITH
  first_date AS (
    SELECT person_id, MIN(cal_date) AS start_date
    FROM (
      SELECT person_id, DATE(datetime) AS cal_date FROM `heart_rate_minute_level`
      UNION ALL
      SELECT person_id, date AS cal_date FROM `activity_summary`
    )
    GROUP BY person_id
  ),

  age_at_baseline AS (
    SELECT
      f.person_id,
      f.start_date,
      EXTRACT(YEAR FROM f.start_date) - CAST(p.year_of_birth AS INT64) AS age_at_start,
      220 - (EXTRACT(YEAR FROM f.start_date) - CAST(p.year_of_birth AS INT64)) AS predicted_max_hr
    FROM first_date f
    JOIN `person` p USING (person_id)
  ),

  hr_daily AS (
    SELECT
      h.person_id,
      DATE(h.datetime) AS cal_date,
      COUNT(*) AS hr_minutes
    FROM `heart_rate_minute_level` h
    JOIN age_at_baseline a USING (person_id)
    WHERE DATE(h.datetime) BETWEEN a.start_date
      AND DATE_ADD(a.start_date, INTERVAL 364 DAY)
    GROUP BY h.person_id, cal_date
  ),

  steps_daily AS (
    SELECT a_s.person_id, a_s.date AS cal_date, a_s.steps
    FROM `activity_summary` a_s
    JOIN age_at_baseline a USING (person_id)
    WHERE a_s.date BETWEEN a.start_date
      AND DATE_ADD(a.start_date, INTERVAL 364 DAY)
  ),

  daily AS (
    SELECT
      COALESCE(h.person_id, s.person_id) AS person_id,
      COALESCE(h.cal_date,  s.cal_date)  AS cal_date,
      IFNULL(h.hr_minutes, 0)            AS hr_minutes,
      IFNULL(s.steps, 0)                 AS steps
    FROM hr_daily h
    FULL OUTER JOIN steps_daily s
      ON h.person_id = s.person_id AND h.cal_date = s.cal_date
  )

  SELECT
    d.person_id,
    COUNTIF(d.hr_minutes >= 600 AND d.steps >= 100) AS valid_days
  FROM daily d
  GROUP BY d.person_id
"

job_valid_days <- bq_dataset_query(cdr_dataset, sql_valid_days, billing = billing_proj)
valid_days_all <- bq_table_download(job_valid_days)

valid_days_all <- fitbit_all %>%
  left_join(valid_days_all, by = 'person_id') %>%
  mutate(valid_days = coalesce(valid_days, 0L))

saveRDS(valid_days_all, "valid_days_all.rds")
message("Participants with >= 1 valid day:   ", sum(valid_days_all$valid_days >= 1))
message("Participants with >= 30 valid days: ", sum(valid_days_all$valid_days >= 30))
Note: Valid days are counted as days with HR >= 600 minutes AND steps >= 100, consistent with the original definition. The exercise threshold (HR >= 60% max) is now based on age-predicted rather than observed maximum HR.

```

## Step 4b: Identify Exercise Blocks Using Age-Predicted Max HR

```{r}
Identify exercise blocks: periods of >= 15 consecutive minutes with HR >= 60% of age-predicted max (Karvonen). This uses age-predicted rather than observed max HR.
# The correct 4b, Create exercise blocks
# Exercise blocks - EXACT METHOD FROM YOUR FOLDER with Karvonen formula

query_blocks_exercise <- "
WITH
hr AS (                                              -- CORRECTED (16,979): TRUE-MINUTE — collapse to one row per person-minute (mean HR)
  SELECT
    person_id,
    DATETIME_TRUNC(CAST(datetime AS DATETIME), MINUTE) AS datetime,
    AVG(heart_rate_value) AS heart_rate_value,
    DATE(datetime) AS cal_date
  FROM `%s.heart_rate_minute_level`
  WHERE person_id IN UNNEST(@ids)
  GROUP BY person_id, DATETIME_TRUNC(CAST(datetime AS DATETIME), MINUTE), DATE(datetime)
),
first_dates AS (
  SELECT
    person_id,
    MIN(cal_date) AS start_date
  FROM hr
  GROUP BY person_id
),
person_age AS (
  SELECT
    person_id,
    year_of_birth
  FROM `%s.person`
  WHERE person_id IN UNNEST(@ids)
),
hr_1y AS (
  SELECT
    h.person_id,
    h.datetime,
    h.heart_rate_value,
    pa.year_of_birth,
    220 - CAST(EXTRACT(YEAR FROM h.datetime) - pa.year_of_birth AS INT64) AS predicted_max_hr
  FROM hr h
  JOIN first_dates f USING (person_id)
  JOIN person_age pa USING (person_id)
  WHERE DATE(h.datetime) BETWEEN f.start_date AND DATE_ADD(f.start_date, INTERVAL 364 DAY)
),
tagged AS (
  SELECT
    h.person_id,
    h.datetime,
    h.heart_rate_value,
    h.heart_rate_value / h.predicted_max_hr AS hr_fraction,
    CASE WHEN h.heart_rate_value / h.predicted_max_hr >= 0.6 THEN 1 ELSE 0 END AS is_exercise
  FROM hr_1y h
),
blocks AS (
  SELECT
    *,
    SUM(CASE WHEN is_exercise = 0 THEN 1 ELSE 0 END)
      OVER (PARTITION BY person_id ORDER BY datetime ROWS BETWEEN 1 PRECEDING AND CURRENT ROW) AS break_flag
  FROM tagged
),
labeled AS (
  SELECT
    *,
    SUM(CASE WHEN break_flag = 2 THEN 1 ELSE 0 END)
      OVER (PARTITION BY person_id ORDER BY datetime) AS block_id
  FROM blocks
)
SELECT
  person_id,
  MIN(datetime) AS block_start_time,
  COUNT(*) AS minutes_in_block,
  AVG(is_exercise) AS avg_hr_fraction
FROM labeled
GROUP BY person_id, block_id
HAVING minutes_in_block >= 15 AND avg_hr_fraction >= 0.6
"

job_blocks <- bq_dataset_query(
  cdr_dataset,
  sprintf(query_blocks_exercise, WORKSPACE_CDR, WORKSPACE_CDR),
  billing = billing_proj,
  parameters = list(ids = person_ids_30d)
)

exercise_blocks_all <- bq_table_download(job_blocks)
message("Total exercise blocks: ", nrow(exercise_blocks_all))
message("Unique participants: ", n_distinct(exercise_blocks_all$person_id))

saveRDS(exercise_blocks_all, "exercise_blocks_all.rds")


Note: Blocks are identified based on HR >= 60% of age-predicted max HR (Karvonen formula: 220 - age at baseline). All downstream timing analyses will be based on these age-predicted blocks instead of observed max HR.

```

## Step 4b: CONTINUED

```{r}
# Query Fitbit activity summary data
sql_activity <- "
SELECT
  person_id,
  date,
  very_active_minutes,
  fairly_active_minutes,
  lightly_active_minutes,
  steps
FROM `%s.activity_summary`
WHERE person_id IN UNNEST(@ids)
"

activity_table <- bq_dataset_query(
  cdr_dataset,
  sprintf(sql_activity, WORKSPACE_CDR),
  parameters = list(ids = person_ids_30d)
)

activity_summary <- bq_table_download(activity_table, max_results = Inf)
message("Downloaded activity_summary for ", n_distinct(activity_summary$person_id), " participants")


```

## Step 5: Validate Concordance with Fitbit Activity Minutes

Correlate HR-derived exercise minutes with Fitbit activity minutes to ensure concordance. Calculate Pearson and Spearman correlations.

```{r}
#Full number 5
# Now run the correlation code
# Prepare daily exercise minutes from exercise blocks
exercise_daily <- exercise_blocks_all %>%
    as.data.table() %>%
    .[, cal_date := as.Date(block_start_time)] %>%
    .[, .(
        day_exercise_min = sum(minutes_in_block, na.rm = TRUE)
    ), by = .(person_id, cal_date)]

# Aggregate to person-level (total exercise minutes in year)
hr_ex_min_annual <- exercise_daily %>%
    .[, .(hr_ex_min_1y = sum(day_exercise_min, na.rm = TRUE)), by = person_id]

# Get Fitbit daily data and aggregate
fitbit_activity_annual <- activity_summary %>%
    as.data.table() %>%
    .[, cal_date := as.Date(date)] %>%
    .[, .(
        very_active_min = coalesce(very_active_minutes, 0),
        fairly_active_min = coalesce(fairly_active_minutes, 0),
        lightly_active_min = coalesce(lightly_active_minutes, 0)
    ), by = .(person_id, cal_date)] %>%
    .[, fitbit_mvpa_min := very_active_min + fairly_active_min] %>%
    .[, fitbit_all_min := fitbit_mvpa_min + lightly_active_min] %>%
    .[, .(
        fitbit_all_min_1y = sum(fitbit_all_min, na.rm = TRUE),
        fitbit_mvpa_min_1y = sum(fitbit_mvpa_min, na.rm = TRUE)
    ), by = person_id]

# Join for correlation analysis
yr1_person_full <- hr_ex_min_annual %>%
    .[fitbit_activity_annual, on = "person_id", nomatch = 0L]

# Correlation across all participants
c_pearson_all_1y  <- with(yr1_person_full, cor(hr_ex_min_1y, fitbit_all_min_1y, use = "complete.obs"))
c_spearman_all_1y <- with(yr1_person_full, cor(hr_ex_min_1y, fitbit_all_min_1y, use = "complete.obs", method = "spearman"))

message("Pearson correlation: ", round(c_pearson_all_1y, 4))
message("Spearman correlation: ", round(c_spearman_all_1y, 4))
message("N participants with both measures: ", nrow(yr1_person_full))
# Check if activity_summary downloaded
if (exists("activity_summary")) {
  message("activity_summary exists: ", nrow(activity_summary), " rows")
} else {
  message("activity_summary still downloading or not loaded")
}

# Check intermediate objects
if (exists("exercise_daily")) {
  message("exercise_daily: ", nrow(exercise_daily), " rows")
}

if (exists("hr_ex_min_annual")) {
  message("hr_ex_min_annual: ", nrow(hr_ex_min_annual), " rows")
}

if (exists("fitbit_activity_annual")) {
  message("fitbit_activity_annual: ", nrow(fitbit_activity_annual), " rows")
}

# CORRECTED (16,979): year-1 Fitbit activity, windowed to each person's HR start
# (previously summed the ENTIRE Fitbit record; the manuscript cohort uses only the first 365 days)
sql_allact_1y <- "
WITH hr_start AS (
  SELECT person_id, MIN(DATE(datetime)) AS start_date
  FROM `heart_rate_minute_level` WHERE person_id IN UNNEST(@ids) GROUP BY person_id
)
SELECT a.person_id,
  SUM(COALESCE(a.very_active_minutes,0)+COALESCE(a.fairly_active_minutes,0)+COALESCE(a.lightly_active_minutes,0)) AS fitbit_all_min_1y,
  SUM(COALESCE(a.very_active_minutes,0)+COALESCE(a.fairly_active_minutes,0))                                     AS fitbit_mvpa_min_1y
FROM `activity_summary` a JOIN hr_start h USING (person_id)
WHERE a.date BETWEEN h.start_date AND DATE_ADD(h.start_date, INTERVAL 364 DAY)
GROUP BY a.person_id"
fitbit_activity_annual <- bq_table_download(
  bq_dataset_query(cdr_dataset, sql_allact_1y, billing = billing_proj,
                   parameters = list(ids = person_ids_30d)), n_max = Inf) %>%
  as.data.table()

message("fitbit_activity_annual computed: ", nrow(fitbit_activity_annual), " rows")

# Join for correlation
yr1_person_full <- hr_ex_min_annual[
  fitbit_activity_annual,
  on = "person_id",
  nomatch = 0L
]

# Correlations
c_pearson_all_1y  <- with(yr1_person_full, cor(hr_ex_min_1y, fitbit_all_min_1y, use = "complete.obs"))
c_spearman_all_1y <- with(yr1_person_full, cor(hr_ex_min_1y, fitbit_all_min_1y, use = "complete.obs", method = "spearman"))

message("========================================")
message("CONCORDANCE RESULTS")
message("========================================")
message("Pearson correlation:  ", round(c_pearson_all_1y, 4))
message("Spearman correlation: ", round(c_spearman_all_1y, 4))
message("N with both measures: ", nrow(yr1_person_full))
message("========================================")




OUTPUT:
Pearson correlation:  0.0414
Spearman correlation: 0.3248
N with both measures: 33312
```

## Step 6: Filter to Central 55% of Log-Ratio Distribution (log55)

```{r}
# Calculate log ratio of HR-derived to Fitbit minutes
yr1_all <- yr1_person_full %>%
  filter(fitbit_all_min_1y > 0) %>%
  mutate(
    log_ratio_1y = log(pmax(hr_ex_min_1y, 1) / fitbit_all_min_1y)
  )
summary(yr1_all$log_ratio_1y)
```

Min. 1st Qu. Median Mean 3rd Qu. Max.

```{r}
-9.9299 -3.3934 -2.0395 -1.9849 -0.6073 9.1238
N with both measures: 33312
# Find 22.5th and 77.5th percentiles (central 55%)
low_q_1y  <- quantile(yr1_all$log_ratio_1y, 0.225, na.rm = TRUE)
high_q_1y <- quantile(yr1_all$log_ratio_1y, 0.775, na.rm = TRUE)
low_q_1y
high_q_1y
22.5% percentile: -3.546572
77.5% percentile: -0.415426
# Filter to central 55% band
cohort_ids_1y_scale55 <- yr1_all %>%
  filter(log_ratio_1y >= low_q_1y,
       log_ratio_1y <= high_q_1y) %>%
  pull(person_id)
length(cohort_ids_1y_scale55)
N filtered to central 55%: 18322
# Create filtered cohort and calculate correlations
yr1_person_scale55 <- yr1_person_full %>%
  filter(person_id %in% cohort_ids_1y_scale55)
# Correlations in the central 55% band
c_pearson_all_1y_scale55 <- with(
  yr1_person_scale55,
  cor(hr_ex_min_1y, fitbit_all_min_1y, use = "complete.obs"))
c_spearman_all_1y_scale55 <- with(
  yr1_person_scale55,
  cor(hr_ex_min_1y, fitbit_all_min_1y, use = "complete.obs", method = "spearman"))
c_pearson_all_1y_scale55
c_spearman_all_1y_scale55
nrow(yr1_person_scale55)
Pearson correlation in central 55% (all activity): 0.5694073
Spearman correlation in central 55% (all activity): 0.775399
N in central 55%: 18322
```

## Step 7: Log55 Analysis with Moderate+Vigorous Activity Only

```{r}
Note: N differs from Step 6 because (1) starting population excludes 2,263 participants with zero MVPA minutes, and (2) the log-ratio distribution for MVPA is centered around 0 (more balanced), vs. all-activity centered around -2, so different quantile cutoffs apply.
# Calculate log ratio with MVPA only
yr1_all_mvpa <- yr1_person_full %>%
  filter(fitbit_mvpa_min_1y > 0) %>%
  mutate(
    log_ratio_mvpa_1y = log(pmax(hr_ex_min_1y, 1) / fitbit_mvpa_min_1y)
  )
summary(yr1_all_mvpa$log_ratio_mvpa_1y)
```

Min. 1st Qu. Median Mean 3rd Qu. Max.

```{r}
-7.52151 -1.30655 -0.03597 0.30894 1.61162 12.72513
N with MVPA data: 31049
# Central 55% band for MVPA
low_q_mvpa_1y  <- quantile(yr1_all_mvpa$log_ratio_mvpa_1y, 0.225, na.rm = TRUE)
high_q_mvpa_1y <- quantile(yr1_all_mvpa$log_ratio_mvpa_1y, 0.775, na.rm = TRUE)
low_q_mvpa_1y
high_q_mvpa_1y
22.5% percentile: -1.463365
77.5% percentile: 1.861446
# Filter to central 55% band
cohort_ids_mvpa_scale55 <- yr1_all_mvpa %>%
  filter(log_ratio_mvpa_1y >= low_q_mvpa_1y,
       log_ratio_mvpa_1y <= high_q_mvpa_1y) %>%
  pull(person_id)
length(cohort_ids_mvpa_scale55)
N filtered to central 55%: 16979   # CORRECTED cohort08072026 (was 17,077)
# Create filtered cohort and calculate correlations
yr1_person_mvpa_scale55 <- yr1_person_full %>%
  filter(person_id %in% cohort_ids_mvpa_scale55)

# Correlations with MVPA only
c_pearson_mvpa_1y_scale55 <- with(
  yr1_person_mvpa_scale55,
  cor(hr_ex_min_1y, fitbit_mvpa_min_1y, use = "complete.obs")
)

c_spearman_mvpa_1y_scale55 <- with(
  yr1_person_mvpa_scale55,
  cor(hr_ex_min_1y, fitbit_mvpa_min_1y, use = "complete.obs", method = "spearman")
)

c_pearson_mvpa_1y_scale55
c_spearman_mvpa_1y_scale55
nrow(yr1_person_mvpa_scale55)
Pearson correlation in central 55% (MVPA only): 0.5598269
Spearman correlation in central 55% (MVPA only): 0.8079528
N in central 55%: 16979
```

## Step 8: Scatter Plots — HR vs Fitbit Concordance (Central 55%)

```{r}
Figure 1: HR vs Fitbit All Activity (Light + Moderate + Vigorous)
Pearson r = 0.569 | Spearman rho = 0.775 | N = 18,322
[See Plots 121.pptx for visualization]
Figure 2: HR vs Fitbit Moderate+Vigorous Activity (MVPA) Only
Pearson r = 0.560 | Spearman rho = 0.808 | N = 16,979
[See Plots 121.pptx for visualization]
```

## Step 9: Elbow Method — Optimal Cluster Determination

```{r}
Clustering the 16,979 MVPA cohort by HR-derived and Fitbit activity patterns
Elbow Method Code:
# Use the data you already have from Step 7 (MVPA cohort summary)
# Create clustering features from available metrics

clustering_data <- yr1_person_mvpa_scale55 %>%
  select(person_id, hr_ex_min_1y, fitbit_mvpa_min_1y) %>%
  # Add any other metrics you want to cluster on
  as.data.frame()

# Scale the data for clustering
X <- scale(clustering_data[, -1])

# Elbow method
best_wss_k <- function(Xm, k, nstart = 5, iter.max = 100) {
  best <- Inf
  n <- nrow(Xm)
  for (s in 1:nstart) {
    centers <- Xm[sample.int(n, k), , drop = FALSE]
    km <- kmeans(Xm, centers = centers, iter.max = iter.max, algorithm = "Lloyd")
    if (km$tot.withinss < best) best <- km$tot.withinss
  }
  best
}

max_k <- 15
wss <- numeric(max_k)
for (k in 1:max_k) {
  wss[k] <- best_wss_k(X, k, nstart = 5)
  print(paste("k =", k, "WSS =", round(wss[k], 2)))
}

# Plot
p <- data.frame(k = 1:max_k, wss = wss) %>%
  ggplot(aes(x = k, y = wss)) +
  geom_point(size = 3) +
  geom_line() +
  labs(x = "Number of Clusters (k)",
       y = "Total Within-Cluster Sum of Squares",
       title = "Elbow Method - MVPA Cohort (N=16,979)") +
  theme_minimal()

print(p)
ggsave("elbow_mvpa_simple.png", width = 8, height = 6)

elbow_results <- data.frame(k = 1:max_k, wss = round(wss, 2))
print(elbow_results)
Elbow Method Results:
k   WSS   | k   WSS  | Interpretation
1  34152 | 9 3547 | Decreasing more gradually
2  17051 | 10 3199 | Diminishing returns begin
3  12275 | 11 2929 | Potential elbow zone
4  8608  | 12 2616 | ELBOW POINT (30% reduction from k=3)
5  7085  | 13 2432 | k=4 to k=5 only 18% reduction
6  5583  | 15 2162 |
Conclusion: Clear elbow point at k=4. WSS drops 50% from k=1-2, 28% from k=2-3, 30% from k=3-4, then only 18% from k=4-5 and <15% per step thereafter. Recommends 4 or 5 clusters.
[See elbow_mvpa_simple.png for visualization]
```

## Step 10: High-Resolution Heatmap Visualization with Cluster Reordering (Doesn’t work, just paste it in, next step works)

Create k=3, 4, 5 heatmaps with cluster labels (Morning, Daytime, Evening) and export as publication-quality PDFs.

Cluster Reordering and Heatmap with Print Display:

```{r}
# Load the saved exercise blocks from Step 4b
exercise_blocks_all <- readRDS("exercise_blocks_all.rds")

# Load MVPA cohort
cohort_ids_mvpa_scale55 <- readRDS("cohort_ids_mvpa_scale55.rds")

cat("exercise_blocks_all loaded:\n")
cat("  Rows:", nrow(exercise_blocks_all), "\n")
cat("  Columns:", paste(names(exercise_blocks_all), collapse = ", "), "\n")

# Create person_bin with proper aggregation (from High res figures code.docx)
person_bin <- exercise_blocks_all %>%
  filter(person_id %in% cohort_ids_mvpa_scale55) %>%
  mutate(
    tod_bin = hour(block_start_time) * 4L + (minute(block_start_time) %/% 15L)
  ) %>%
  count(person_id, tod_bin, name = "n") %>%
  group_by(person_id) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

cat("\nperson_bin created:\n")
cat("  Rows:", nrow(person_bin), "\n")
cat("  Persons:", n_distinct(person_bin$person_id), "\n")
cat("  Columns:", paste(names(person_bin), collapse = ", "), "\n")

# K-means clustering
person_summary <- person_bin %>%
  group_by(person_id) %>%
  summarise(total_sessions = sum(n), avg_pct = mean(pct), .groups = "drop")

set.seed(42)
kmeans_fit <- kmeans(person_summary[, c("total_sessions", "avg_pct")], centers = 3)
person_summary$cluster <- kmeans_fit$cluster

cat("\nK-means k=3 cluster sizes:\n")
print(table(person_summary$cluster))

# Add cluster assignments to person_bin
person_bin <- person_bin %>%
  left_join(person_summary %>% select(person_id, cluster), by = "person_id") %>%
  rename(cluster_grp = cluster)

# ---- 4) Order participants within cluster (NO peak ordering) + make a GLOBAL x index ----
order_df <- person_bin %>%
  group_by(person_id, cluster_grp) %>%
  summarise(total_sessions = sum(n), .groups = "drop") %>%
  arrange(cluster_grp, person_id) %>%
  group_by(cluster_grp) %>%
  mutate(x_within = row_number()) %>%
  ungroup()

sizes <- order_df %>%
  count(cluster_grp, name = "n_clust") %>%
  arrange(cluster_grp) %>%
  mutate(offset = c(0, cumsum(n_clust)[-n()]))

order_df <- order_df %>%
  left_join(sizes %>% select(cluster_grp, offset), by = "cluster_grp") %>%
  mutate(x_idx = x_within + offset)

plot_df <- person_bin %>%
  inner_join(order_df %>% select(person_id, cluster_grp, x_idx), by = c("person_id","cluster_grp")) %>%
  mutate(
    time_minutes = tod_bin * 15,
    pct_plot = pmin(pct, 30)
  )

# ---- 5) True cluster boundaries for dashed separators + label centers ----
bounds <- sizes %>%
  mutate(
    xmin = offset + 1,
    xmax = offset + n_clust,
    xmid = (xmin + xmax) / 2
  )

vlines <- bounds %>% slice(1:(n()-1)) %>% pull(xmax) + 0.5

# ---- 6) Heatmap (cap at 30%) ----
ggplot(plot_df, aes(x = x_idx, y = time_minutes, fill = pct_plot)) +
  geom_raster() +
  scale_fill_gradient(
    low = "white", high = "red",
    limits = c(0, 30),
    breaks = c(10, 20, 30),
    labels = function(x) paste0(x, "%"),
    name = "% of sessions"
  ) +
  geom_vline(xintercept = vlines, linetype = "dashed", color = "grey35") +
  annotate(
    "text",
    x = bounds$xmid, y = 0,
    label = as.character(bounds$cluster_grp),
    vjust = -0.8, fontface = "bold"
  ) +
  scale_y_reverse(
    limits = c(1440, 0),
    breaks = seq(0, 1440, by = 60),
    labels = function(mins) {
      h <- (mins %/% 60) %% 24
      m <- mins %% 60
      ampm <- ifelse(h < 12, "AM", "PM")
      h12 <- h %% 12
      h12 <- ifelse(h12 == 0, 12, h12)
      sprintf("%02d:%02d %s", h12, m, ampm)
    }
  ) +
  labs(x = "Participants", y = "Time of Day") +
  coord_cartesian(clip = "off") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank()
  )

cat("\nHeatmap complete. Figure 2: Exercise Timing Patterns by Cluster k=3 MVPA Cohort\n")Repeat for k=4 and k=5: Substitute cluster assignments, adjust filenames (k4, k5). The print() statement displays each figure in RStudio, allowing review before exporting.


```

## Step 10: High-Resolution Heatmap Visualization with Cluster Reordering

```{r}
# Load data
exercise_blocks_all <- readRDS("exercise_blocks_all.rds")
cohort_ids_mvpa_scale55 <- readRDS("cohort_ids_mvpa_scale55.rds")

# Create person_bin
person_bin <- exercise_blocks_all %>%
  filter(person_id %in% cohort_ids_mvpa_scale55) %>%
  mutate(
    tod_bin = hour(block_start_time) * 4L + (minute(block_start_time) %/% 15L)
  ) %>%
  count(person_id, tod_bin, name = "n") %>%
  group_by(person_id) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

cat("person_bin created:\n")
cat("  Rows:", nrow(person_bin), "\n")
cat("  Unique persons:", n_distinct(person_bin$person_id), "\n")

# Create WIDE matrix: person_id (rows) × tod_bin 0-95 (columns)
mat_pct <- xtabs(pct ~ person_id + tod_bin, data = person_bin)
mat_pct <- mat_pct[, as.character(0:95), drop = FALSE]

# PRESERVE PERSON IDs
person_ids <- as.integer(rownames(mat_pct))
X <- matrix(as.numeric(mat_pct), nrow = nrow(mat_pct), ncol = ncol(mat_pct))

cat("\nClusterization matrix:\n")
cat("  Persons:", nrow(X), "\n")
cat("  Time-of-day bins:", ncol(X), "\n")
cat("  All finite:", all(is.finite(X)), "\n")

# K-means on full distribution (k=3, 4, 5)
for (k_val in c(3, 4, 5)) {
  cat("\n====== K-means k =", k_val, "======\n")

  set.seed(42)
  kmeans_fit <- kmeans(X, centers = k_val, nstart = 10, iter.max = 100)

  cat("Cluster sizes:\n")
  print(table(kmeans_fit$cluster))

  # Create person_id -> cluster mapping (using preserved person_ids)
  person_clust <- data.frame(
    person_id = person_ids,
    cluster = kmeans_fit$cluster
  )

  # Save for later use
  saveRDS(person_clust, paste0("person_clusters_k", k_val, ".rds"))
  cat("Saved: person_clusters_k", k_val, ".rds\n")
}

cat("\nAll 3 cluster assignments saved!\n")

# ====== HIGH-RESOLUTION HEATMAP EXPORT (k=3) ======

k_val <- 3

person_clust <- readRDS(paste0("person_clusters_k", k_val, ".rds"))

# Reorder clusters: 2→1(Morning), 1→2(Daytime), 3→3(Evening)
person_clust$cluster_reordered <- ifelse(person_clust$cluster == 2, "Morning",
                                         ifelse(person_clust$cluster == 1, "Daytime", "Evening"))
person_clust$cluster_reordered <- factor(person_clust$cluster_reordered,
                                         levels = c("Morning", "Daytime", "Evening"))

person_bin_k <- person_bin %>%
  left_join(person_clust %>% select(person_id, cluster_reordered), by = "person_id") %>%
  rename(cluster_grp = cluster_reordered)

# Order participants: Morning (left) → Daytime (middle) → Evening (right)
order_df <- person_bin_k %>%
  group_by(person_id, cluster_grp) %>%
  summarise(total_sessions = sum(n), .groups = "drop") %>%
  arrange(cluster_grp, person_id) %>%
  group_by(cluster_grp) %>%
  mutate(x_within = row_number()) %>%
  ungroup()

sizes <- order_df %>%
  count(cluster_grp, name = "n_clust") %>%
  arrange(cluster_grp) %>%
  mutate(offset = c(0, cumsum(n_clust)[-n()]))

order_df <- order_df %>%
  left_join(sizes %>% select(cluster_grp, offset), by = "cluster_grp") %>%
  mutate(x_idx = x_within + offset)

plot_df <- person_bin_k %>%
  inner_join(order_df %>% select(person_id, cluster_grp, x_idx), by = c("person_id","cluster_grp")) %>%
  mutate(
    time_minutes = tod_bin * 15,
    pct_plot = pmin(pct, 30)  # Back to 30% cap
  )

bounds <- sizes %>%
  mutate(
    xmin = offset + 1,
    xmax = offset + n_clust,
    xmid = (xmin + xmax) / 2
  )

vlines <- bounds %>% slice(1:(n()-1)) %>% pull(xmax) + 0.5

# High-resolution heatmap
fig_heatmap <- ggplot(plot_df, aes(x = x_idx, y = time_minutes, fill = pct_plot)) +
  geom_raster() +
  scale_fill_gradient(
    low = "white", high = "red",
    limits = c(0, 30),
    breaks = c(10, 20, 30),
    labels = function(x) paste0(x, "%"),
    name = "% of sessions"
  ) +
  geom_vline(xintercept = vlines, linetype = "dashed", color = "grey35") +
  annotate(
    "text",
    x = bounds$xmid, y = 0,
    label = as.character(bounds$cluster_grp),
    vjust = -0.8, fontface = "bold"
  ) +
  scale_y_reverse(
    limits = c(1440, 0),
    breaks = seq(0, 1440, by = 60),
    labels = function(mins) {
      h <- (mins %/% 60) %% 24
      m <- mins %% 60
      ampm <- ifelse(h < 12, "AM", "PM")
      h12 <- h %% 12
      h12 <- ifelse(h12 == 0, 12, h12)
      sprintf("%02d:%02d %s", h12, m, ampm)
    }
  ) +
  labs(x = "Participants", y = "Time of Day") +
  coord_cartesian(clip = "off") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank()
  )

# Export as high-resolution PDF (Nature double-column width)
ggsave(
  filename = "Figure_2_Exercise_Timing_Heatmap_k3.pdf",
  plot = fig_heatmap,
  width = 7.2,    # Nature double-column width (inches)
  height = 5.0,   # adjust as needed
  units = "in",
  device = cairo_pdf  # publication-quality PDF
)

cat("High-res PDF exported: Figure_2_Exercise_Timing_Heatmap_k3.pdf\n")

```

## Step 10: Heatmap high res print

```{r}
So this code worked: # ====== HIGH-RESOLUTION HEATMAP EXPORT (k=3) ====== k_val <- 3 person_clust <- readRDS(paste0("person_clusters_k", k_val, ".rds")) # Reorder clusters: 2→1(Morning), 1→2(Daytime), 3→3(Evening) person_clust$cluster_reordered <- ifelse(person_clust$cluster == 2, "Morning", ifelse(person_clust$cluster == 1, "Daytime", "Evening")) person_clust$cluster_reordered <- factor(person_clust$cluster_reordered, levels = c("Morning", "Daytime", "Evening")) person_bin_k <- person_bin %>% left_join(person_clust %>% select(person_id, cluster_reordered), by = "person_id") %>% rename(cluster_grp = cluster_reordered) # Order participants: Morning (left) → Daytime (middle) → Evening (right) order_df <- person_bin_k %>% group_by(person_id, cluster_grp) %>% summarise(total_sessions = sum(n), .groups = "drop") %>% arrange(cluster_grp, person_id) %>% group_by(cluster_grp) %>% mutate(x_within = row_number()) %>% ungroup() sizes <- order_df %>% count(cluster_grp, name = "n_clust") %>% arrange(cluster_grp) %>% mutate(offset = c(0, cumsum(n_clust)[-n()])) order_df <- order_df %>% left_join(sizes %>% select(cluster_grp, offset), by = "cluster_grp") %>% mutate(x_idx = x_within + offset) plot_df <- person_bin_k %>% inner_join(order_df %>% select(person_id, cluster_grp, x_idx), by = c("person_id","cluster_grp")) %>% mutate( time_minutes = tod_bin * 15, pct_plot = pmin(pct, 30) # Back to 30% cap ) bounds <- sizes %>% mutate( xmin = offset + 1, xmax = offset + n_clust, xmid = (xmin + xmax) / 2 ) vlines <- bounds %>% slice(1:(n()-1)) %>% pull(xmax) + 0.5 # High-resolution heatmap fig_heatmap <- ggplot(plot_df, aes(x = x_idx, y = time_minutes, fill = pct_plot)) + geom_raster() + scale_fill_gradient( low = "white", high = "red", limits = c(0, 30), breaks = c(10, 20, 30), labels = function(x) paste0(x, "%"), name = "% of sessions" ) + geom_vline(xintercept = vlines, linetype = "dashed", color = "grey35") + annotate( "text", x = bounds$xmid, y = 0, label = as.character(bounds$cluster_grp), vjust = -0.8, fontface = "bold" ) + scale_y_reverse( limits = c(1440, 0), breaks = seq(0, 1440, by = 60), labels = function(mins) { h <- (mins %/% 60) %% 24 m <- mins %% 60 ampm <- ifelse(h < 12, "AM", "PM") h12 <- h %% 12 h12 <- ifelse(h12 == 0, 12, h12) sprintf("%02d:%02d %s", h12, m, ampm) } ) + labs(x = "Participants", y = "Time of Day") + coord_cartesian(clip = "off") + theme_minimal() + theme( axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid = element_blank() ) # Export as high-resolution PDF (Nature double-column width) ggsave( filename = "Figure_2_Exercise_Timing_Heatmap_k3.pdf", plot = fig_heatmap, width = 7.2, # Nature double-column width (inches) height = 5.0, # adjust as needed units = "in", device = cairo_pdf # publication-quality PDF ) cat("High-res PDF exported: Figure_2_Exercise_Timing_Heatmap_k3.pdf\n") -- it produced a high resolution heatmap that was exported. The only problem is that there is random gray in the colorscale when I export it, the printed version doesn't have that which i like. Do you understand what the problem is? I want to keep the percentages and everything in the code the exact same. I just want to change the color scale so it is simply white to red when I export it. Keep this code above. Then also keep this code below becaues it removed the gray:

# ====== HIGH-RESOLUTION HEATMAP EXPORT (k=3) ======

library(dplyr)
library(tidyr)
library(ggplot2)

k_val <- 3

person_clust <- readRDS(paste0("person_clusters_k", k_val, ".rds"))

# Reorder clusters: 2→1(Morning), 1→2(Daytime), 3→3(Evening)
person_clust$cluster_reordered <- ifelse(
  person_clust$cluster == 2, "Morning",
  ifelse(person_clust$cluster == 1, "Daytime", "Evening")
)

person_clust$cluster_reordered <- factor(
  person_clust$cluster_reordered,
  levels = c("Morning", "Daytime", "Evening")
)

person_bin_k <- person_bin %>%
  left_join(
    person_clust %>% select(person_id, cluster_reordered),
    by = "person_id"
  ) %>%
  rename(cluster_grp = cluster_reordered)

# Order participants: Morning (left) → Daytime (middle) → Evening (right)
order_df <- person_bin_k %>%
  group_by(person_id, cluster_grp) %>%
  summarise(total_sessions = sum(n), .groups = "drop") %>%
  arrange(cluster_grp, person_id) %>%
  group_by(cluster_grp) %>%
  mutate(x_within = row_number()) %>%
  ungroup()

sizes <- order_df %>%
  count(cluster_grp, name = "n_clust") %>%
  arrange(cluster_grp) %>%
  mutate(offset = c(0, cumsum(n_clust)[-n()]))

order_df <- order_df %>%
  left_join(sizes %>% select(cluster_grp, offset), by = "cluster_grp") %>%
  mutate(x_idx = x_within + offset)

plot_df <- person_bin_k %>%
  inner_join(
    order_df %>% select(person_id, cluster_grp, x_idx),
    by = c("person_id", "cluster_grp")
  ) %>%
  mutate(
    time_minutes = tod_bin * 15,
    pct_plot = pmin(pct, 30)   # keep exact same 30% cap
  ) %>%
  select(x_idx, cluster_grp, time_minutes, pct_plot)

# ---- KEY FIX: complete all participant × time bins so missing tiles plot as white ----
plot_df <- plot_df %>%
  complete(
    x_idx,
    time_minutes = seq(0, 1425, by = 15),
    fill = list(pct_plot = 0)
  )

bounds <- sizes %>%
  mutate(
    xmin = offset + 1,
    xmax = offset + n_clust,
    xmid = (xmin + xmax) / 2
  )

vlines <- bounds %>%
  slice(1:(n() - 1)) %>%
  pull(xmax) + 0.5

# High-resolution heatmap
fig_heatmap <- ggplot(plot_df, aes(x = x_idx, y = time_minutes, fill = pct_plot)) +
  geom_raster() +
  scale_fill_gradient(
    low = "white",
    high = "red",
    limits = c(0, 30),
    breaks = c(10, 20, 30),
    labels = function(x) paste0(x, "%"),
    name = "% of sessions",
    na.value = "white"
  ) +
  geom_vline(xintercept = vlines, linetype = "dashed", color = "grey35") +
  annotate(
    "text",
    x = bounds$xmid,
    y = 0,
    label = as.character(bounds$cluster_grp),
    vjust = -0.8,
    fontface = "bold"
  ) +
  scale_y_reverse(
    limits = c(1440, 0),
    breaks = seq(0, 1440, by = 60),
    labels = function(mins) {
      h <- (mins %/% 60) %% 24
      m <- mins %% 60
      ampm <- ifelse(h < 12, "AM", "PM")
      h12 <- h %% 12
      h12 <- ifelse(h12 == 0, 12, h12)
      sprintf("%02d:%02d %s", h12, m, ampm)
    }
  ) +
  labs(x = "Participants", y = "Time of Day") +
  coord_cartesian(clip = "off") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

# Export as high-resolution PDF (Nature double-column width)
ggsave(
  filename = "Figure_2_Exercise_Timing_Heatmap_k3.pdf",
  plot = fig_heatmap,
  width = 7.2,
  height = 5.0,
  units = "in",
  device = cairo_pdf
)

cat("High-res PDF exported: Figure_2_Exercise_Timing_Heatmap_k3.pdf\n")


















```

## Step 11: High res elbow

```{r}
High res code for elbow method:

library(dplyr)
library(lubridate)
library(tidyr)

stopifnot(exists("exercise_blocks_all"), exists("cohort_ids_mvpa_scale55"))
set.seed(1)

# -------------------------
# 1) Current analytic IDs = post-log55 cohort
# -------------------------
ids_current <- as.integer(cohort_ids_mvpa_scale55)

cat("Sample size (N):", length(ids_current), "\n")

# -------------------------
# 2) Build person × 96-bin PERCENT matrix (0–100), missing bins = 0
# -------------------------
blocks <- exercise_blocks_all %>%
  transmute(
    person_id = as.integer(person_id),
    tod_bin   = hour(block_start_time) * 4L + (minute(block_start_time) %/% 15L)
  ) %>%
  filter(person_id %in% ids_current)

X_df <- blocks %>%
  count(person_id, tod_bin, name = "n") %>%
  group_by(person_id) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

all_bins <- tidyr::expand_grid(
  person_id = ids_current,
  tod_bin = 0:95
)

X_df_full <- all_bins %>%
  left_join(X_df, by = c("person_id", "tod_bin")) %>%
  mutate(pct = coalesce(pct, 0))

mat_pct <- xtabs(pct ~ person_id + tod_bin, data = X_df_full)
mat_pct <- mat_pct[, as.character(0:95), drop = FALSE]

X <- matrix(as.numeric(mat_pct), nrow = nrow(mat_pct), ncol = ncol(mat_pct))
stopifnot(all(is.finite(X)))

cat("Matrix dimensions:", nrow(X), "participants x", ncol(X), "bins\n")

# -------------------------
# 3) Elbow: WSS for k = 1..15
# -------------------------
best_wss_k <- function(Xm, k, nstart = 3, iter.max = 100) {
  best <- Inf
  n <- nrow(Xm)

  for (s in 1:nstart) {
    centers <- Xm[sample.int(n, k), , drop = FALSE]
    km <- stats::kmeans(
      Xm,
      centers = centers,
      iter.max = iter.max,
      algorithm = "Lloyd"
    )
    if (km$tot.withinss < best) best <- km$tot.withinss
  }
  best
}

max_k <- 15
wss <- numeric(max_k)

for (k in 1:max_k) {
  cat("Running k =", k, "\n")
  wss[k] <- best_wss_k(X, k, nstart = 3, iter.max = 100)
}

# -------------------------
# 4) Optional on-screen plot
# -------------------------
plot(
  1:max_k, wss,
  type = "b", pch = 19,
  xlab = "Number of Clusters (k)",
  ylab = "Total Within-Cluster Sum of Squares (WSS)"
)

# -------------------------
# 5) High-resolution PDF export
# -------------------------
while (!is.null(dev.list())) dev.off()

outfile <- sprintf("Elbow_WSS_log55_%s.pdf", format(Sys.time(), "%Y%m%d_%H%M%S"))

pdf(
  outfile,
  width = 3.5,
  height = 3.0,
  family = "Helvetica",
  pointsize = 8,
  useDingbats = FALSE
)

par(mar = c(4.1, 6.2, 1.2, 0.8), las = 1)

plot(
  1:max_k, wss,
  type = "b", pch = 19,
  xlab = "Number of clusters (k)",
  ylab = "",
  yaxt = "n"
)

y_at <- pretty(wss)
axis(2, at = y_at, labels = formatC(y_at, format = "e", digits = 1))

old_las <- par("las")
par(las = 0)
mtext("Total within-cluster sum of squares (WSS)", side = 2, line = 4.4)
par(las = old_las)

box()
dev.off()

cat("High-res elbow PDF exported:", outfile, "\n")

```

## Step 12: High res supplemental figure 6 (correlation volcano plot)

```{r}

library(ggplot2)
library(scales)
library(dplyr)

# Build df_scatter from the 16,979 MVPA cohort
df_scatter <- yr1_person_mvpa_scale55 %>%
  transmute(
    fitbit_total_minutes = fitbit_mvpa_min_1y,
    hr_derived_ex_minutes = hr_ex_min_1y
  )

cat("Sample size (N): ", nrow(df_scatter), "\n")

BASE_FAMILY <- "Arial"   # or "Helvetica"
BASE_SIZE   <- 7         # pt
TITLE_SIZE  <- 8

p <- ggplot(df_scatter, aes(x = fitbit_total_minutes, y = hr_derived_ex_minutes)) +
  geom_point(size = 0.6, alpha = 0.40) +
  labs(
    x = "Fitbit moderate + vigorous activity minutes",
    y = "HR-derived exercise minutes"
  ) +
  scale_x_continuous(labels = label_scientific()) +
  scale_y_continuous(labels = label_scientific()) +
  theme_bw(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(
    text = element_text(family = BASE_FAMILY),
    axis.title = element_text(size = BASE_SIZE),
    axis.text  = element_text(size = BASE_SIZE),
    axis.ticks = element_line(linewidth = 0.5),
    axis.line  = element_line(linewidth = 0.5),
    plot.margin = margin(4, 6, 4, 6, unit = "pt")
  )

p

ggsave(
  "Supplemental_Figure_6_MVPA_scatter_singlecol.pdf",
  plot = p,
  width = 3.5,
  height = 3.5,
  units = "in",
  device = cairo_pdf
)


```

## Step 13: Line pot Figure 1b, Time of day

```{r}
library(dplyr)
library(ggplot2)
library(lubridate)
library(tidyr)

person_clust_k3 <- readRDS("person_clusters_k3.rds")

ids_16979 <- yr1_person_mvpa_scale55 %>%
  distinct(person_id) %>%
  mutate(person_id = as.integer(person_id))

person_clust_k3$cluster_reordered <- ifelse(
  person_clust_k3$cluster == 2, "Morning",
  ifelse(person_clust_k3$cluster == 1, "Daytime", "Evening")
)

person_clust_k3$cluster_reordered <- factor(
  person_clust_k3$cluster_reordered,
  levels = c("Morning", "Daytime", "Evening")
)

clust_map <- person_clust_k3 %>%
  distinct(person_id, cluster_reordered) %>%
  mutate(
    person_id = as.integer(person_id),
    cluster = cluster_reordered
  ) %>%
  select(person_id, cluster)

person_hour <- exercise_blocks_all %>%
  mutate(person_id = as.integer(person_id)) %>%
  semi_join(ids_16979, by = "person_id") %>%
  inner_join(clust_map, by = "person_id") %>%
  mutate(hour = lubridate::hour(block_start_time)) %>%
  count(person_id, cluster, hour, name = "n_sessions") %>%
  group_by(person_id, cluster) %>%
  mutate(pct_sessions = 100 * n_sessions / sum(n_sessions)) %>%
  ungroup()

BASE_FAMILY <- "Arial"
BASE_SIZE   <- 7
AXIS_TEXT_X <- 6
TITLE_SIZE  <- 8

COLS <- c(
  "Morning" = "#D55E00",
  "Daytime" = "#CC79A7",
  "Evening" = "#0072B2"
)

person_hour_full <- person_hour %>%
  tidyr::complete(
    tidyr::nesting(person_id, cluster),
    hour = 0:23,
    fill = list(pct_sessions = 0)
  )

cluster_hour_ci <- person_hour_full %>%
  group_by(cluster, hour) %>%
  summarise(
    n_people = n(),
    mean_pct = mean(pct_sessions, na.rm = TRUE),
    sd_pct   = sd(pct_sessions, na.rm = TRUE),
    se_pct   = sd_pct / sqrt(n_people),
    pct_lo   = mean_pct - 1.96 * se_pct,
    pct_hi   = mean_pct + 1.96 * se_pct,
    .groups = "drop"
  )

cluster_hour_ci %>%
  group_by(cluster) %>%
  slice_max(order_by = mean_pct, n = 3, with_ties = FALSE) %>%
  arrange(cluster, hour)

yr  <- range(c(cluster_hour_ci$pct_lo, cluster_hour_ci$pct_hi), na.rm = TRUE)
pad <- 0.25

fig <- ggplot(cluster_hour_ci, aes(x = hour, y = mean_pct, color = cluster, fill = cluster)) +
  geom_ribbon(aes(ymin = pct_lo, ymax = pct_hi), alpha = 0.18, color = NA) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.8) +
  scale_x_continuous(
    breaks = 0:23,
    labels = sprintf("%02d:00–%02d:00", 0:23, (1:24) %% 24)
  ) +
  scale_color_manual(values = COLS) +
  scale_fill_manual(values = COLS) +
  coord_cartesian(ylim = c(yr[1] - pad, yr[2] + pad)) +
  labs(
    title = "Distribution of HR-derived exercise sessions across the day (1-year, N=16,979)",
    subtitle = "Mean participant-level % of sessions starting in each hour; shaded bands are 95% CIs across participants",
    x = "Hour of day (session start)",
    y = "% of total exercise sessions",
    color = "Cluster",
    fill  = "Cluster"
  ) +
  theme_minimal(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
  theme(
    text = element_text(family = BASE_FAMILY),
    plot.title    = element_text(size = TITLE_SIZE, face = "plain"),
    plot.subtitle = element_text(size = BASE_SIZE),
    axis.title    = element_text(size = BASE_SIZE),
    axis.text     = element_text(size = BASE_SIZE),
    axis.text.x   = element_text(size = AXIS_TEXT_X, angle = 90, vjust = 0.5, hjust = 1),
    legend.title  = element_text(size = BASE_SIZE),
    legend.text   = element_text(size = BASE_SIZE),
    panel.grid.minor = element_blank(),
    plot.margin = margin(4, 6, 4, 6, unit = "pt")
  )

fig

ggsave(
  filename = "Figure_1B_lineplot_16979_doublecol.pdf",
  plot = fig,
  width = 7.2,
  height = 4.0,
  units = "in",
  device = cairo_pdf
)













```

## Step 14: Prevalence and Incidence

```{r}
library(bigrquery)
library(dplyr)

# ====== ENV ======
cdr_dataset  <- Sys.getenv("WORKSPACE_CDR")
billing_proj <- Sys.getenv("GOOGLE_PROJECT")

stopifnot(nzchar(cdr_dataset), nzchar(billing_proj))

# ====== LOAD 16,979 COHORT IDS ======
person_clust_k3 <- readRDS("person_clusters_k3.rds")
cohort_ids_k3 <- as.integer(person_clust_k3$person_id)

# ====== ICD-BASED PREVALENT + INCIDENT OUTCOMES ======
sql_icd_outcomes_k3 <- "
WITH cohort AS (
  SELECT person_id
  FROM UNNEST(@ids) AS person_id
),
spans AS (
  SELECT
    person_id,
    MIN(date) AS start_date,
    DATE_ADD(MIN(date), INTERVAL 364 DAY) AS end_date
  FROM `activity_summary`
  WHERE person_id IN (SELECT person_id FROM cohort)
  GROUP BY person_id
),
cohort_index AS (
  SELECT
    c.person_id,
    s.end_date AS index_date
  FROM cohort c
  JOIN spans s USING (person_id)
),
cond AS (
  SELECT
    ci.person_id,
    ci.index_date,
    co.condition_start_date,
    LOWER(src.vocabulary_id) AS source_vocab,
    src.concept_code         AS source_code
  FROM cohort_index ci
  LEFT JOIN `condition_occurrence` co
    ON co.person_id = ci.person_id
  LEFT JOIN `concept` src
    ON co.condition_source_concept_id = src.concept_id
),

flagged AS (
  SELECT
    person_id,
    index_date,
    condition_start_date,

    -- Hypertension
    CASE WHEN (
      (source_vocab = 'icd10cm' AND source_code IN (
        'I10','I12','I15','I15.0','I15.1','I15.2','I27.0','I27.2','I27.20','I87.3','K76.6',
        'O10','O10.01','O13','O16'
      )) OR
      (source_vocab = 'icd9cm' AND source_code IN (
        '401','401.0','401.1','403','403.91','405','405.91','416.0','459.3','642','642.2','642.3'
      ))
    ) THEN 1 ELSE 0 END AS htn_flag,

    -- Hyperlipidemia
    CASE WHEN (
      (source_vocab = 'icd10cm' AND source_code IN ('E78.2','E78.4')) OR
      (source_vocab = 'icd9cm'  AND source_code IN ('272.2','272.4'))
    ) THEN 1 ELSE 0 END AS hld_flag,

    -- Diabetes
    CASE WHEN (
      (source_vocab = 'icd10cm' AND source_code IN (
        'E08','E08.2','E08.4','E08.9','E09',
        'E11','E11.2','E11.3','E11.4','E11.5','E11.9','E11.32','E11.33','E11.35','E11.36',
        'E11.41','E11.42','E11.43','E11.62','E11.311',
        'E13','E13.32','E13.35','E13.40','E13.42'
      )) OR
      (source_vocab = 'icd9cm' AND source_code IN (
        '249','249.6','249.8','250','250.0','250.00','250.01','250.4','250.5','250.7',
        '250.10','250.11','250.33','250.41','250.51','250.61','357.2','362.01','362.02',
        '362.04','362.07','648.0'
      ))
    ) THEN 1 ELSE 0 END AS dm_flag,

    -- Obesity
    CASE WHEN (
      (source_vocab = 'icd10cm' AND source_code IN ('E66','E66.0','E66.01','E66.1','E66.2','O99.21')) OR
      (source_vocab = 'icd9cm'  AND source_code IN ('278.00','278.01','278.03','649.10','V85.54'))
    ) THEN 1 ELSE 0 END AS obesity_flag,

    -- CAD
    CASE WHEN (
      (source_vocab = 'icd10cm' AND source_code IN (
        'I20.1','I21','I21.2','I21.4','I21.A1','I23','I24','I25','I25.1','I25.2','I25.10',
        'I25.11','I25.70','I25.82','I25.110','Z95.5'
      )) OR
      (source_vocab = 'icd9cm' AND source_code IN (
        '410','410.4','412','414','414.01','414.2','414.05'
      ))
    ) THEN 1 ELSE 0 END AS cad_flag,

    -- AFib
    CASE WHEN (
      (source_vocab = 'icd10cm' AND source_code IN ('I48.0','I48.1','I48.2','I48.11','I48.91')) OR
      (source_vocab = 'icd9cm'  AND source_code IN ('427.31'))
    ) THEN 1 ELSE 0 END AS afib_flag

  FROM cond
)

SELECT
  person_id,

  -- prevalent
  MAX(CASE WHEN htn_flag = 1 AND condition_start_date <= index_date THEN 1 ELSE 0 END) AS htn_prevalent,
  MAX(CASE WHEN hld_flag = 1 AND condition_start_date <= index_date THEN 1 ELSE 0 END) AS hld_prevalent,
  MAX(CASE WHEN dm_flag = 1 AND condition_start_date <= index_date THEN 1 ELSE 0 END) AS dm_prevalent,
  MAX(CASE WHEN obesity_flag = 1 AND condition_start_date <= index_date THEN 1 ELSE 0 END) AS obesity_prevalent,
  MAX(CASE WHEN cad_flag = 1 AND condition_start_date <= index_date THEN 1 ELSE 0 END) AS cad_prevalent,
  MAX(CASE WHEN afib_flag = 1 AND condition_start_date <= index_date THEN 1 ELSE 0 END) AS afib_prevalent,

  -- incident
  MIN(CASE WHEN htn_flag = 1 AND condition_start_date > index_date THEN condition_start_date END) AS htn_outcome_date,
  MIN(CASE WHEN hld_flag = 1 AND condition_start_date > index_date THEN condition_start_date END) AS hld_outcome_date,
  MIN(CASE WHEN dm_flag = 1 AND condition_start_date > index_date THEN condition_start_date END) AS dm_outcome_date,
  MIN(CASE WHEN obesity_flag = 1 AND condition_start_date > index_date THEN condition_start_date END) AS obesity_outcome_date,
  MIN(CASE WHEN cad_flag = 1 AND condition_start_date > index_date THEN condition_start_date END) AS cad_outcome_date,
  MIN(CASE WHEN afib_flag = 1 AND condition_start_date > index_date THEN condition_start_date END) AS afib_outcome_date

FROM flagged
GROUP BY person_id
"

job_k3_outcomes <- bq_dataset_query(
  cdr_dataset,
  sql_icd_outcomes_k3,
  billing = billing_proj,
  parameters = list(ids = cohort_ids_k3)
)

outcomes_k3_icd <- bq_table_download(job_k3_outcomes)

saveRDS(outcomes_k3_icd, "outcomes_k3_icd.rds")

dim(outcomes_k3_icd)
head(outcomes_k3_icd)



yr1_person_k3_icd <- person_clust_k3 %>%
  select(person_id, cluster) %>%
  distinct() %>%
  left_join(outcomes_k3_icd, by = "person_id") %>%
  mutate(
    across(
      c(htn_prevalent, hld_prevalent, dm_prevalent,
        obesity_prevalent, cad_prevalent, afib_prevalent),
      ~ coalesce(., 0L)
    ),
    incident_htn     = if_else(!is.na(htn_outcome_date), 1L, 0L),
    incident_hld     = if_else(!is.na(hld_outcome_date), 1L, 0L),
    incident_dm      = if_else(!is.na(dm_outcome_date), 1L, 0L),
    incident_obesity = if_else(!is.na(obesity_outcome_date), 1L, 0L),
    incident_cad     = if_else(!is.na(cad_outcome_date), 1L, 0L),
    incident_afib    = if_else(!is.na(afib_outcome_date), 1L, 0L)
  )

saveRDS(yr1_person_k3_icd, "yr1_person_k3_icd.rds")


library(dplyr)

outcomes_k3_by_cluster <- outcomes_k3_icd %>%
  left_join(
    person_clust_k3 %>% select(person_id, cluster),
    by = "person_id"
  )

# prevalence by cluster
prevalence_by_cluster <- outcomes_k3_by_cluster %>%
  group_by(cluster) %>%
  summarise(
    n_cluster = n(),
    htn_prev_n = sum(htn_prevalent, na.rm = TRUE),
    htn_prev_pct = 100 * mean(htn_prevalent, na.rm = TRUE),
    hld_prev_n = sum(hld_prevalent, na.rm = TRUE),
    hld_prev_pct = 100 * mean(hld_prevalent, na.rm = TRUE),
    dm_prev_n = sum(dm_prevalent, na.rm = TRUE),
    dm_prev_pct = 100 * mean(dm_prevalent, na.rm = TRUE),
    obesity_prev_n = sum(obesity_prevalent, na.rm = TRUE),
    obesity_prev_pct = 100 * mean(obesity_prevalent, na.rm = TRUE),
    cad_prev_n = sum(cad_prevalent, na.rm = TRUE),
    cad_prev_pct = 100 * mean(cad_prevalent, na.rm = TRUE),
    afib_prev_n = sum(afib_prevalent, na.rm = TRUE),
    afib_prev_pct = 100 * mean(afib_prevalent, na.rm = TRUE),
    .groups = "drop"
  )

print(prevalence_by_cluster)
View(prevalence_by_cluster)
outcomes_k3_by_cluster <- outcomes_k3_icd %>%
  left_join(
    person_clust_k3 %>%
      mutate(
        cluster_label = case_when(
          cluster == 2 ~ "Morning",
          cluster == 1 ~ "Daytime",
          cluster == 3 ~ "Evening"
        )
      ) %>%
      select(person_id, cluster_label),
    by = "person_id"
  )

write.csv(prevalence_by_cluster, "prevalence_by_cluster.csv", row.names = FALSE)

library(dplyr)

incidence_by_cluster <- outcomes_k3_icd %>%
  left_join(
    person_clust_k3 %>%
      mutate(
        cluster_label = case_when(
          cluster == 2 ~ "Morning",
          cluster == 1 ~ "Daytime",
          cluster == 3 ~ "Evening"
        )
      ) %>%
      select(person_id, cluster_label),
    by = "person_id"
  ) %>%
  mutate(
    incident_htn = if_else(htn_prevalent == 0 & !is.na(htn_outcome_date), 1L, 0L),
    incident_hld = if_else(hld_prevalent == 0 & !is.na(hld_outcome_date), 1L, 0L),
    incident_dm = if_else(dm_prevalent == 0 & !is.na(dm_outcome_date), 1L, 0L),
    incident_obesity = if_else(obesity_prevalent == 0 & !is.na(obesity_outcome_date), 1L, 0L),
    incident_cad = if_else(cad_prevalent == 0 & !is.na(cad_outcome_date), 1L, 0L),
    incident_afib = if_else(afib_prevalent == 0 & !is.na(afib_outcome_date), 1L, 0L)
  ) %>%
  group_by(cluster_label) %>%
  summarise(
    n_cluster = n(),

    htn_at_risk = sum(htn_prevalent == 0, na.rm = TRUE),
    htn_inc_n = sum(incident_htn, na.rm = TRUE),
    htn_inc_pct = 100 * htn_inc_n / htn_at_risk,

    hld_at_risk = sum(hld_prevalent == 0, na.rm = TRUE),
    hld_inc_n = sum(incident_hld, na.rm = TRUE),
    hld_inc_pct = 100 * hld_inc_n / hld_at_risk,

    dm_at_risk = sum(dm_prevalent == 0, na.rm = TRUE),
    dm_inc_n = sum(incident_dm, na.rm = TRUE),
    dm_inc_pct = 100 * dm_inc_n / dm_at_risk,

    obesity_at_risk = sum(obesity_prevalent == 0, na.rm = TRUE),
    obesity_inc_n = sum(incident_obesity, na.rm = TRUE),
    obesity_inc_pct = 100 * obesity_inc_n / obesity_at_risk,

    cad_at_risk = sum(cad_prevalent == 0, na.rm = TRUE),
    cad_inc_n = sum(incident_cad, na.rm = TRUE),
    cad_inc_pct = 100 * cad_inc_n / cad_at_risk,

    afib_at_risk = sum(afib_prevalent == 0, na.rm = TRUE),
    afib_inc_n = sum(incident_afib, na.rm = TRUE),
    afib_inc_pct = 100 * afib_inc_n / afib_at_risk,
    .groups = "drop"
  )

print(incidence_by_cluster)
View(incidence_by_cluster)

write.csv(incidence_by_cluster, "incidence_by_cluster.csv", row.names = FALSE)

Unadjusted prev and inc

fit_inc_hr <- function(df, prevalent_var, event_date_var) {
  cox_df <- make_cox_data(df, prevalent_var, event_date_var)

  fit <- coxph(Surv(time_days, event) ~ cluster_label, data = cox_df)
  sm <- summary(fit)

  coefs <- as.data.frame(sm$coefficients)
  cis   <- as.data.frame(sm$conf.int)

  out <- data.frame(
    term     = rownames(coefs),
    p_value  = coefs[, ncol(coefs)],
    HR       = cis[, 1],
    CI_low   = cis[, 3],
    CI_high  = cis[, 4],
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      comparison = gsub("^cluster_label", "", term),
      comparison = paste0(comparison, " vs Daytime")
    ) %>%
    select(comparison, HR, CI_low, CI_high, p_value)

  out
}

inc_results <- bind_rows(
  fit_inc_hr(dat_inc, "htn_prevalent",     "htn_outcome_date")     %>% mutate(outcome = "Hypertension"),
  fit_inc_hr(dat_inc, "hld_prevalent",     "hld_outcome_date")     %>% mutate(outcome = "Hyperlipidemia"),
  fit_inc_hr(dat_inc, "dm_prevalent",      "dm_outcome_date")      %>% mutate(outcome = "Diabetes"),
  fit_inc_hr(dat_inc, "obesity_prevalent", "obesity_outcome_date") %>% mutate(outcome = "Obesity"),
  fit_inc_hr(dat_inc, "cad_prevalent",     "cad_outcome_date")     %>% mutate(outcome = "CAD"),
  fit_inc_hr(dat_inc, "afib_prevalent",    "afib_outcome_date")    %>% mutate(outcome = "AFib")
) %>%
  select(outcome, comparison, HR, CI_low, CI_high, p_value)

print(inc_results)
View(inc_results)

write_xlsx(
  list(
    Prevalence_Unadjusted = prev_results,
    Incidence_Unadjusted  = inc_results
  ),
  path = "unadjusted_prevalence_incidence_k3.xlsx"
)

cat("Saved: unadjusted_prevalence_incidence_k3.xlsx\n")






```

## Step 15: Covariates

```{r}
library(bigrquery)
library(dplyr)
library(stringr)
library(lubridate)

# =========================================================
# 0) ENV
# =========================================================
cdr_ds <- Sys.getenv("WORKSPACE_CDR")
proj   <- Sys.getenv("GOOGLE_PROJECT")

stopifnot(nzchar(cdr_ds), nzchar(proj))

# =========================================================
# 1) START WITH THE 16,979 COHORT
# =========================================================
person_clust_k3 <- readRDS("person_clusters_k3.rds")

person_clust_k3 <- person_clust_k3 %>%
  mutate(
    cluster_label = case_when(
      cluster == 2 ~ "Morning",
      cluster == 1 ~ "Daytime",
      cluster == 3 ~ "Evening",
      TRUE ~ NA_character_
    ),
    cluster_label = factor(cluster_label, levels = c("Morning", "Daytime", "Evening"))
  )

ids_16979 <- person_clust_k3 %>%
  distinct(person_id) %>%
  mutate(person_id = as.integer(person_id))

person_ids_16979 <- ids_16979$person_id

cat("N in 16,979 cohort:", length(person_ids_16979), "\n")

# =========================================================
# 2) BASIC EXERCISE VARIABLES FROM EXISTING OBJECTS
# =========================================================
# assumes yr1_person_mvpa_scale55 exists from your concordance/log55 workflow
base_16979 <- yr1_person_mvpa_scale55 %>%
  select(person_id, hr_ex_min_1y, fitbit_all_min_1y, fitbit_mvpa_min_1y) %>%
  distinct(person_id, .keep_all = TRUE) %>%
  mutate(
    person_id = as.integer(person_id),
    total_exercise_10k = fitbit_all_min_1y / 10000
  ) %>%
  left_join(
    person_clust_k3 %>% select(person_id, cluster, cluster_label),
    by = "person_id"
  )

# =========================================================
# 3) AGE + SEX
# =========================================================
sql_demo <- "
WITH cohort AS (
  SELECT person_id
  FROM UNNEST(@ids) AS person_id
),
spans AS (
  SELECT
    person_id,
    MIN(date) AS start_date,
    DATE_ADD(MIN(date), INTERVAL 364 DAY) AS index_date
  FROM `activity_summary`
  WHERE person_id IN (SELECT person_id FROM cohort)
  GROUP BY person_id
)
SELECT
  p.person_id,
  p.gender_concept_id,
  g.concept_name AS gender_name,
  p.birth_datetime,
  p.year_of_birth,
  s.index_date
FROM `person` p
JOIN cohort c USING (person_id)
LEFT JOIN `concept` g
  ON p.gender_concept_id = g.concept_id
LEFT JOIN spans s
  ON p.person_id = s.person_id
"

job_demo <- bq_dataset_query(
  cdr_ds,
  sql_demo,
  billing = proj,
  parameters = list(ids = person_ids_16979)
)

demo_raw_16979 <- bq_table_download(job_demo)

demo_16979 <- demo_raw_16979 %>%
  mutate(
    birth_date = case_when(
      !is.na(birth_datetime) ~ as.Date(birth_datetime),
      !is.na(year_of_birth)  ~ as.Date(paste0(year_of_birth, "-07-01")),
      TRUE                   ~ NA_Date_
    ),
    age = as.numeric(difftime(index_date, birth_date, units = "days")) / 365.25,
    gender_name_lower = str_to_lower(gender_name),
    sex = case_when(                                 # CORRECTED (16,979): EXACT match
      gender_name_lower == "female" ~ "Female",      # (substring "male" also matches "female" -> old bug labeled all females Male)
      gender_name_lower == "male"   ~ "Male",
      TRUE ~ "Other/Unknown"
    )
  ) %>%
  select(person_id, age, sex)

# =========================================================
# 4) BMI NEAR INDEX DATE
# =========================================================
sql_bmi <- "
WITH cohort AS (
  SELECT person_id
  FROM UNNEST(@ids) AS person_id
),
spans AS (
  SELECT
    person_id,
    MIN(date) AS start_date,
    DATE_ADD(MIN(date), INTERVAL 364 DAY) AS index_date
  FROM `activity_summary`
  WHERE person_id IN (SELECT person_id FROM cohort)
  GROUP BY person_id
),
bmi_meas AS (
  SELECT
    m.person_id,
    m.measurement_date,
    m.value_as_number AS bmi,
    s.index_date
  FROM `measurement` m
  JOIN spans s
    ON m.person_id = s.person_id
  WHERE m.person_id IN (SELECT person_id FROM cohort)
    AND m.measurement_concept_id = 3038553
    AND m.measurement_date BETWEEN DATE_SUB(s.index_date, INTERVAL 365 DAY)
                               AND DATE_ADD(s.index_date, INTERVAL 365 DAY)
),
ranked AS (
  SELECT
    person_id,
    bmi,
    measurement_date,
    index_date,
    ROW_NUMBER() OVER (
      PARTITION BY person_id
      ORDER BY ABS(DATE_DIFF(measurement_date, index_date, DAY))
    ) AS rn
  FROM bmi_meas
)
SELECT
  person_id,
  bmi AS bmi_index,
  measurement_date AS bmi_measurement_date
FROM ranked
WHERE rn = 1
"

job_bmi <- bq_dataset_query(
  cdr_ds,
  sql_bmi,
  billing = proj,
  parameters = list(ids = person_ids_16979)
)

bmi_16979 <- bq_table_download(job_bmi)

# =========================================================
# 5) PPI LIFESTYLE
# =========================================================
sql_ppi_lifestyle <- "
WITH cohort AS (
  SELECT person_id
  FROM UNNEST(@ids) AS person_id
),
ppi AS (
  SELECT
    o.person_id,
    o.observation_date,
    q.concept_name AS question,
    a.concept_name AS answer
  FROM observation o
  JOIN concept q
    ON o.observation_concept_id = q.concept_id
  LEFT JOIN concept a
    ON o.value_as_concept_id = a.concept_id
  WHERE o.person_id IN (SELECT person_id FROM cohort)
    AND (
      LOWER(q.concept_name) LIKE '%income%' OR
      LOWER(q.concept_name) LIKE '%household income%' OR
      LOWER(q.concept_name) LIKE '%alcohol%' OR
      LOWER(q.concept_name) LIKE '%how often do you have a drink%' OR
      LOWER(q.concept_name) LIKE '%smoke%' OR
      LOWER(q.concept_name) LIKE '%tobacco%'
    )
)
SELECT *
FROM ppi
"

job_ppi <- bq_dataset_query(
  cdr_ds,
  sql_ppi_lifestyle,
  billing = proj,
  parameters = list(ids = person_ids_16979)
)

ppi_raw_16979 <- bq_table_download(
  job_ppi,
  n_max = Inf,
  page_size = 50000
)

ppi_income_16979 <- ppi_raw_16979 %>%
  filter(str_detect(str_to_lower(question), "income")) %>%
  filter(!is.na(answer)) %>%
  group_by(person_id) %>%
  arrange(observation_date) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  mutate(answer_lower = str_to_lower(answer)) %>%
  transmute(
    person_id,
    income_cat = case_when(
      str_detect(answer_lower, "0k 10k")   |
        str_detect(answer_lower, "10k 25k")  |
        str_detect(answer_lower, "25k 35k")  ~ "Low",
      str_detect(answer_lower, "35k 50k")    ~ "Low–Mid",
      str_detect(answer_lower, "50k 75k")  |
        str_detect(answer_lower, "75k 100k") ~ "Mid",
      str_detect(answer_lower, "100k 150k") |
        str_detect(answer_lower, "150k 200k") |
        str_detect(answer_lower, "200k")      ~ "High",
      TRUE ~ "Unknown"
    )
  )

ppi_alcohol_16979 <- ppi_raw_16979 %>%
  filter(str_to_lower(question) == "how often do you have a drink containing alcohol") %>%
  filter(!is.na(answer)) %>%
  group_by(person_id) %>%
  arrange(observation_date) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  mutate(answer_lower = str_to_lower(answer)) %>%
  transmute(
    person_id,
    alcohol_cat = case_when(
      str_detect(answer_lower, "never") ~ "Never",
      str_detect(answer_lower, "monthly or less") ~ "Occasional",
      str_detect(answer_lower, "2[- ]4 times a month") ~ "Occasional",
      str_detect(answer_lower, "2[- ]3 times a week") ~ "Regular",
      str_detect(answer_lower, "4 or more.*week") ~ "Regular",
      TRUE ~ "Unknown"
    )
  )

ppi_smoking_raw_16979 <- ppi_raw_16979 %>%
  filter(
    str_detect(str_to_lower(question), "smok") |
      str_detect(str_to_lower(question), "tobacco")
  )

ppi_smoking_16979 <- ppi_smoking_raw_16979 %>%
  group_by(person_id) %>%
  arrange(observation_date) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  mutate(
    answer_lower = str_to_lower(answer),
    question_lower = str_to_lower(question)
  ) %>%
  transmute(
    person_id,
    smoking_cat = case_when(
      str_detect(answer_lower, "no, never") |
        answer_lower == "no" |
        str_detect(answer_lower, "non-user") ~ "Never",
      str_detect(answer_lower, "ex-smoker") |
        str_detect(answer_lower, "former") |
        str_detect(answer_lower, "used to") |
        str_detect(answer_lower, "quit") |
        str_detect(answer_lower, "stopped") ~ "Former",
      (
        str_detect(answer_lower, "yes") &
          str_detect(question_lower, "current")
      ) |
        str_detect(answer_lower, "current") |
        str_detect(answer_lower, "every day") |
        str_detect(answer_lower, "some day") |
        str_detect(answer_lower, "smokes now") |
        str_detect(answer_lower, "tobacco or its derivatives user") ~ "Current",
      TRUE ~ "Unknown"
    )
  )

# =========================================================
# 6) RACE / ETHNICITY GROUP
# =========================================================
race_job_16979 <- bq_dataset_query(
  cdr_ds,
  "
  SELECT person_id, race
  FROM cb_search_person
  WHERE person_id IN UNNEST(@ids)
  ",
  billing = proj,
  parameters = list(ids = person_ids_16979)
)

race_16979_raw <- bq_table_download(race_job_16979)

race_16979 <- race_16979_raw %>%
  mutate(
    race_group = case_when(
      str_detect(race, regex("white", ignore_case = TRUE)) ~ "White",
      str_detect(race, regex("black|african", ignore_case = TRUE)) ~ "Black",
      str_detect(race, regex("asian", ignore_case = TRUE)) ~ "Asian",
      str_detect(race, regex("more than one", ignore_case = TRUE)) ~ "Multiple",
      is.na(race) | race == "" ~ "Unknown",
      TRUE ~ "Other"
    )
  ) %>%
  select(person_id, race_group)

# =========================================================
# 7) SLEEP
# =========================================================
sleep_daily_job_16979 <- bq_dataset_query(
  cdr_ds,
  "
  SELECT
    person_id,
    sleep_date,
    is_main_sleep,
    minute_in_bed,
    minute_asleep,
    minute_after_wakeup,
    minute_awake,
    minute_restless
  FROM ds_sleep_daily_summary
  WHERE person_id IN UNNEST(@ids)
  ",
  billing = proj,
  parameters = list(ids = person_ids_16979)
)

sleep_daily_16979_raw <- bq_table_download(sleep_daily_job_16979)

sleep_daily_16979 <- sleep_daily_16979_raw %>%
  filter(is_main_sleep == "true") %>%
  group_by(person_id, sleep_date) %>%
  summarise(
    night_in_bed_min = sum(minute_in_bed, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(person_id) %>%
  summarise(
    median_sleep_min = median(night_in_bed_min, na.rm = TRUE),
    mean_sleep_min   = mean(night_in_bed_min, na.rm = TRUE),
    n_nights_sleep   = n(),
    .groups = "drop"
  ) %>%
  mutate(
    median_sleep_hours = median_sleep_min / 60,
    mean_sleep_hours   = mean_sleep_min / 60
  )

# =========================================================
# 8) ACTIVITY DAILY SUMMARY FEATURES
# =========================================================
activity_daily_job_16979 <- bq_dataset_query(
  cdr_ds,
  "
  SELECT
    person_id,
    date,
    steps,
    lightly_active_minutes,
    fairly_active_minutes,
    very_active_minutes
  FROM activity_summary
  WHERE person_id IN UNNEST(@ids)
  ",
  billing = proj,
  parameters = list(ids = person_ids_16979)
)

activity_daily_16979_raw <- bq_table_download(activity_daily_job_16979)

activity_summary_16979 <- activity_daily_16979_raw %>%
  group_by(person_id) %>%
  summarise(
    median_steps = median(steps, na.rm = TRUE),
    median_light_min = median(lightly_active_minutes, na.rm = TRUE),
    median_moderate_min = median(fairly_active_minutes, na.rm = TRUE),
    median_vigorous_min = median(very_active_minutes, na.rm = TRUE),
    .groups = "drop"
  )

# =========================================================
# 9) FINAL MERGE
# =========================================================
covars_16979 <- base_16979 %>%
  left_join(demo_16979, by = "person_id") %>%
  left_join(bmi_16979 %>% select(person_id, bmi_index), by = "person_id") %>%
  left_join(ppi_income_16979, by = "person_id") %>%
  left_join(ppi_alcohol_16979, by = "person_id") %>%
  left_join(ppi_smoking_16979, by = "person_id") %>%
  left_join(race_16979, by = "person_id") %>%
  left_join(sleep_daily_16979, by = "person_id") %>%
  left_join(activity_summary_16979, by = "person_id") %>%
  mutate(
    cluster = factor(cluster),
    cluster_label = factor(cluster_label, levels = c("Morning", "Daytime", "Evening")),
    sex = factor(sex),
    race_group = factor(race_group),
    income_cat = factor(income_cat),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

saveRDS(covars_16979, "covars_16979.rds")

cat("Saved covars_16979.rds\n")
glimpse(covars_16979)


```

## Step 16: Fully adjusted prevalence and models 1,2,3

```{r}
library(dplyr)
library(broom)
library(stringr)

# ---------------------------------
# 1) Build prevalence analysis file
# ---------------------------------
prev_16979 <- covars_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prev = htn_prevalent,
        hld_prev = hld_prevalent,
        dm_prev  = dm_prevalent,
        ob_prev  = obesity_prevalent,
        cad_prev = cad_prevalent,
        af_prev  = afib_prevalent
      ),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening")),
    sex = factor(sex),
    income_cat = factor(income_cat),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat),
    race_group = factor(race_group)
  )

# ---------------------------------
# 2) Helper to fit logistic model
# ---------------------------------
fit_prev_model <- function(df, outcome_var, formula_rhs) {
  fml <- as.formula(paste0(outcome_var, " ~ ", formula_rhs))

  df_clean <- df %>%
    filter(!is.na(.data[[outcome_var]]))

  glm(fml, data = df_clean, family = binomial)
}

extract_cluster_or <- function(fit, outcome_name, model_name) {
  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(str_detect(term, "^cluster_label")) %>%
    mutate(
      outcome = outcome_name,
      model = model_name,
      comparison = case_when(
        term == "cluster_labelMorning" ~ "Morning vs Daytime",
        term == "cluster_labelEvening" ~ "Evening vs Daytime",
        TRUE ~ term
      ),
      `OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high)
    ) %>%
    select(
      model,
      outcome,
      comparison,
      `OR (95% CI)`,
      p_value = p.value
    )
}

# ---------------------------------
# 3) Model formulas
# ---------------------------------
rhs_m1 <- "cluster_label + age + sex"

rhs_m2 <- paste(
  "cluster_label + age + sex +",
  "income_cat + alcohol_cat + smoking_cat"
)

rhs_m3 <- paste(
  "cluster_label + age + sex +",
  "income_cat + alcohol_cat + smoking_cat +",
  "median_sleep_hours + total_exercise_10k"
)

# If you want race included, swap rhs_m2 / rhs_m3 to:
# rhs_m2 <- "cluster_label + age + sex + income_cat + alcohol_cat + smoking_cat + race_group"
# rhs_m3 <- "cluster_label + age + sex + income_cat + alcohol_cat + smoking_cat + race_group + median_sleep_hours + total_exercise_10k"

# ---------------------------------
# 4) Run models for all 6 outcomes
# ---------------------------------
run_all_models <- function(df, rhs, model_name) {
  bind_rows(
    extract_cluster_or(fit_prev_model(df, "htn_prev", rhs), "Hypertension", model_name),
    extract_cluster_or(fit_prev_model(df, "hld_prev", rhs), "Hyperlipidemia", model_name),
    extract_cluster_or(fit_prev_model(df, "dm_prev",  rhs), "Diabetes", model_name),
    extract_cluster_or(fit_prev_model(df, "ob_prev",  rhs), "Obesity", model_name),
    extract_cluster_or(fit_prev_model(df, "cad_prev", rhs), "CAD", model_name),
    extract_cluster_or(fit_prev_model(df, "af_prev",  rhs), "AFib", model_name)
  )
}

model1_results_16979 <- run_all_models(prev_16979, rhs_m1, "Model 1")
model2_results_16979 <- run_all_models(prev_16979, rhs_m2, "Model 2")
model3_results_16979 <- run_all_models(prev_16979, rhs_m3, "Model 3")

nested_prev_table_16979 <- bind_rows(
  model1_results_16979,
  model2_results_16979,
  model3_results_16979
)

print(nested_prev_table_16979, n = nrow(nested_prev_table_16979))
View(nested_prev_table_16979)

if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(writexl)

write_xlsx(
  list(
    Nested_Prevalence_Models_16979 = nested_prev_table_16979
  ),
  path = "nested_prevalence_models_16979.xlsx"
)

cat("Saved: nested_prevalence_models_16979.xlsx\n")


```

## Step 17: Incidence adjusted

```{r}
library(dplyr)
library(survival)
library(broom)
library(stringr)

# ---------------------------------
# 1) Build analysis table
# ---------------------------------
inc_16979 <- covars_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prevalent,
        htn_outcome_date,
        hld_prevalent,
        hld_outcome_date,
        dm_prevalent,
        dm_outcome_date,
        obesity_prevalent,
        obesity_outcome_date,
        cad_prevalent,
        cad_outcome_date,
        afib_prevalent,
        afib_outcome_date
      ),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening")),
    sex = factor(sex),
    income_cat = factor(income_cat),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

# ---------------------------------
# 2) Pull index date + last EHR date
# ---------------------------------
cdr_ds <- Sys.getenv("WORKSPACE_CDR")
proj   <- Sys.getenv("GOOGLE_PROJECT")

person_ids_16979 <- unique(inc_16979$person_id)

sql_followup <- "
WITH cohort AS (
  SELECT person_id
  FROM UNNEST(@ids) AS person_id
),
spans AS (
  SELECT
    person_id,
    MIN(date) AS start_date,
    DATE_ADD(MIN(date), INTERVAL 364 DAY) AS end_date
  FROM `activity_summary`
  WHERE person_id IN (SELECT person_id FROM cohort)
  GROUP BY person_id
),
ehr_dates AS (
  SELECT person_id, MAX(dt) AS last_ehr_date
  FROM (
    SELECT person_id, DATE(condition_start_date) AS dt
    FROM `condition_occurrence`
    WHERE person_id IN (SELECT person_id FROM cohort)

    UNION ALL
    SELECT person_id, DATE(procedure_date) AS dt
    FROM `procedure_occurrence`
    WHERE person_id IN (SELECT person_id FROM cohort)

    UNION ALL
    SELECT person_id, DATE(drug_exposure_start_date) AS dt
    FROM `drug_exposure`
    WHERE person_id IN (SELECT person_id FROM cohort)

    UNION ALL
    SELECT person_id, DATE(measurement_date) AS dt
    FROM `measurement`
    WHERE person_id IN (SELECT person_id FROM cohort)

    UNION ALL
    SELECT person_id, DATE(visit_start_date) AS dt
    FROM `visit_occurrence`
    WHERE person_id IN (SELECT person_id FROM cohort)
  )
  GROUP BY person_id
)
SELECT
  s.person_id,
  s.end_date AS index_date,
  e.last_ehr_date
FROM spans s
LEFT JOIN ehr_dates e USING (person_id)
"

job_followup <- bq_dataset_query(
  cdr_ds,
  sql_followup,
  billing = proj,
  parameters = list(ids = person_ids_16979)
)

followup_16979 <- bq_table_download(job_followup)

inc_16979 <- inc_16979 %>%
  left_join(followup_16979, by = "person_id")



make_cox_model3 <- function(df, prevalent_var, event_date_var) {
  cox_df <- df %>%
    filter(.data[[prevalent_var]] == 0L) %>%
    mutate(
      event_date = .data[[event_date_var]],
      follow_end = pmin(event_date, last_ehr_date, na.rm = TRUE),
      time_days = as.numeric(follow_end - index_date),
      event = if_else(
        !is.na(event_date) & !is.na(last_ehr_date) & event_date <= last_ehr_date,
        1L, 0L
      )
    ) %>%
    filter(
      !is.na(time_days),
      time_days > 0,
      !is.na(event),
      !is.na(cluster_label),
      !is.na(age),
      !is.na(sex),
      !is.na(income_cat),
      !is.na(alcohol_cat),
      !is.na(smoking_cat),
      !is.na(median_sleep_hours),
      !is.na(total_exercise_10k)
    ) %>%
    mutate(
      cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening"))
    )

  fit <- coxph(
    Surv(time_days, event) ~
      cluster_label + age + sex +
      income_cat + alcohol_cat + smoking_cat +
      median_sleep_hours + total_exercise_10k,
    data = cox_df
  )

  list(data = cox_df, fit = fit)
}

extract_cox_cluster <- function(fit_obj, outcome_name) {
  tidy(fit_obj, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(str_detect(term, "^cluster_label")) %>%
    mutate(
      outcome = outcome_name,
      comparison = case_when(
        term == "cluster_labelMorning" ~ "Morning vs Daytime",
        term == "cluster_labelEvening" ~ "Evening vs Daytime",
        TRUE ~ term
      ),
      `HR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high)
    ) %>%
    select(
      outcome,
      comparison,
      `HR (95% CI)`,
      p_value = p.value
    )
}


fit_htn_m3 <- make_cox_model3(inc_16979, "htn_prevalent", "htn_outcome_date")
fit_hld_m3 <- make_cox_model3(inc_16979, "hld_prevalent", "hld_outcome_date")
fit_dm_m3  <- make_cox_model3(inc_16979, "dm_prevalent", "dm_outcome_date")
fit_ob_m3  <- make_cox_model3(inc_16979, "obesity_prevalent", "obesity_outcome_date")
fit_cad_m3 <- make_cox_model3(inc_16979, "cad_prevalent", "cad_outcome_date")
fit_af_m3  <- make_cox_model3(inc_16979, "afib_prevalent", "afib_outcome_date")

incidence_model3_results <- bind_rows(
  extract_cox_cluster(fit_htn_m3$fit, "Hypertension"),
  extract_cox_cluster(fit_hld_m3$fit, "Hyperlipidemia"),
  extract_cox_cluster(fit_dm_m3$fit,  "Diabetes"),
  extract_cox_cluster(fit_ob_m3$fit,  "Obesity"),
  extract_cox_cluster(fit_cad_m3$fit, "CAD"),
  extract_cox_cluster(fit_af_m3$fit,  "AFib")
)

print(incidence_model3_results, n = nrow(incidence_model3_results))
View(incidence_model3_results)


if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(writexl)

write_xlsx(
  list(
    Incidence_Model3_16979 = incidence_model3_results
  ),
  path = "incidence_model3_16979.xlsx"
)

cat("Saved: incidence_model3_16979.xlsx\n")



```

## Step 17: Incidence adjusted	(with race adjusted)

```{r}
make_cox_model3 <- function(df, prevalent_var, event_date_var) {
  cox_df <- df %>%
    filter(.data[[prevalent_var]] == 0L) %>%
    mutate(
      event_date = .data[[event_date_var]],
      follow_end = pmin(event_date, last_ehr_date, na.rm = TRUE),
      time_days = as.numeric(follow_end - index_date),
      event = if_else(
        !is.na(event_date) & !is.na(last_ehr_date) & event_date <= last_ehr_date,
        1L, 0L
      )
    ) %>%
    filter(
      !is.na(time_days),
      time_days > 0,
      !is.na(event),
      !is.na(cluster_label),
      !is.na(age),
      !is.na(sex),
      !is.na(race_group),
      !is.na(income_cat),
      !is.na(alcohol_cat),
      !is.na(smoking_cat),
      !is.na(median_sleep_hours),
      !is.na(total_exercise_10k)
    ) %>%
    mutate(
      cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening")),
      sex = factor(sex),
      race_group = factor(race_group),
      income_cat = factor(income_cat),
      alcohol_cat = factor(alcohol_cat),
      smoking_cat = factor(smoking_cat)
    )

  fit <- coxph(
    Surv(time_days, event) ~
      cluster_label + age + sex + race_group +
      income_cat + alcohol_cat + smoking_cat +
      median_sleep_hours + total_exercise_10k,
    data = cox_df
  )

  list(data = cox_df, fit = fit)
}



fit_htn_m3 <- make_cox_model3(inc_16979, "htn_prevalent", "htn_outcome_date")
fit_hld_m3 <- make_cox_model3(inc_16979, "hld_prevalent", "hld_outcome_date")
fit_dm_m3  <- make_cox_model3(inc_16979, "dm_prevalent", "dm_outcome_date")
fit_ob_m3  <- make_cox_model3(inc_16979, "obesity_prevalent", "obesity_outcome_date")
fit_cad_m3 <- make_cox_model3(inc_16979, "cad_prevalent", "cad_outcome_date")
fit_af_m3  <- make_cox_model3(inc_16979, "afib_prevalent", "afib_outcome_date")

incidence_model3_results <- bind_rows(
  extract_cox_cluster(fit_htn_m3$fit, "Hypertension"),
  extract_cox_cluster(fit_hld_m3$fit, "Hyperlipidemia"),
  extract_cox_cluster(fit_dm_m3$fit,  "Diabetes"),
  extract_cox_cluster(fit_ob_m3$fit,  "Obesity"),
  extract_cox_cluster(fit_cad_m3$fit, "CAD"),
  extract_cox_cluster(fit_af_m3$fit,  "AFib")
)

print(incidence_model3_results, n = nrow(incidence_model3_results))
View(incidence_model3_results)



write_xlsx(
  list(
    Incidence_Model3_16979 = incidence_model3_results
  ),
  path = "incidence_model3_16979.xlsx"
)

cat("Saved: incidence_model3_16979.xlsx\n")



```

## Step 18: Code for Table 1	(Included versus Excluded)

```{r}
library(bigrquery)
library(dplyr)
library(stringr)
library(lubridate)
library(tidyr)
library(writexl)

# =========================================================
# 0) ENV + IDs
# =========================================================
cdr_ds <- Sys.getenv("WORKSPACE_CDR")
proj   <- Sys.getenv("GOOGLE_PROJECT")
stopifnot(nzchar(cdr_ds), nzchar(proj))

# Parent cohort = 33,402 with Fitbit + EHR + >=30 valid days
cohort_30d <- readRDS("cohort_30d.rds")
ids_33402 <- cohort_30d %>%
  distinct(person_id) %>%
  mutate(person_id = as.integer(person_id))

person_ids_33402 <- ids_33402$person_id

# Included = 16,979 post-log55 MVPA cohort
ids_16979 <- yr1_person_mvpa_scale55 %>%
  distinct(person_id) %>%
  mutate(person_id = as.integer(person_id))

cat("Parent cohort N =", length(person_ids_33402), "\n")
cat("Included cohort N =", nrow(ids_16979), "\n")

# =========================================================
# 1) BUILD BASE 33,402 EXERCISE TABLE
#    (uses objects already created in your workflow)
# =========================================================
# hr_ex_min_annual and fitbit_activity_annual were created earlier from
# exercise_blocks_all and activity_summary in the 33,402 cohort workflow.

hr_ex_min_annual <- hr_ex_min_annual %>%
  mutate(person_id = as.integer(person_id))

fitbit_activity_annual <- fitbit_activity_annual %>%
  mutate(person_id = as.integer(person_id))

base_33402 <- ids_33402 %>%
  left_join(hr_ex_min_annual, by = "person_id") %>%
  left_join(fitbit_activity_annual, by = "person_id") %>%
  mutate(
    total_exercise_10k = fitbit_all_min_1y / 10000
  )

# =========================================================
# 2) AGE + SEX FOR 33,402
# =========================================================
sql_demo_33402 <- "
WITH cohort AS (
  SELECT person_id
  FROM UNNEST(@ids) AS person_id
),
spans AS (
  SELECT
    person_id,
    MIN(date) AS start_date,
    DATE_ADD(MIN(date), INTERVAL 364 DAY) AS index_date
  FROM `activity_summary`
  WHERE person_id IN (SELECT person_id FROM cohort)
  GROUP BY person_id
)
SELECT
  p.person_id,
  p.gender_concept_id,
  g.concept_name AS gender_name,
  p.birth_datetime,
  p.year_of_birth,
  s.index_date
FROM `person` p
JOIN cohort c USING (person_id)
LEFT JOIN `concept` g
  ON p.gender_concept_id = g.concept_id
LEFT JOIN spans s
  ON p.person_id = s.person_id
"

job_demo_33402 <- bq_dataset_query(
  cdr_ds,
  sql_demo_33402,
  billing = proj,
  parameters = list(ids = person_ids_33402)
)

demo_raw_33402 <- bq_table_download(job_demo_33402)

demo_33402 <- demo_raw_33402 %>%
  mutate(
    birth_date = case_when(
      !is.na(birth_datetime) ~ as.Date(birth_datetime),
      !is.na(year_of_birth)  ~ as.Date(paste0(year_of_birth, "-07-01")),
      TRUE                   ~ NA_Date_
    ),
    age = as.numeric(difftime(index_date, birth_date, units = "days")) / 365.25,
    gender_name_lower = str_to_lower(gender_name),
    sex = case_when(                                 # CORRECTED (16,979): EXACT match
      gender_name_lower == "female" ~ "Female",      # (substring "male" also matches "female" -> old bug labeled all females Male)
      gender_name_lower == "male"   ~ "Male",
      TRUE ~ "Other/Unknown"
    )
  ) %>%
  select(person_id, age, sex)

# =========================================================
# 3) RACE GROUP FOR 33,402
# =========================================================
race_job_33402 <- bq_dataset_query(
  cdr_ds,
  "
  SELECT person_id, race
  FROM cb_search_person
  WHERE person_id IN UNNEST(@ids)
  ",
  billing = proj,
  parameters = list(ids = person_ids_33402)
)

race_33402_raw <- bq_table_download(race_job_33402)

race_33402 <- race_33402_raw %>%
  mutate(
    race_group = case_when(
      str_detect(race, regex("white", ignore_case = TRUE)) ~ "White",
      str_detect(race, regex("black|african", ignore_case = TRUE)) ~ "Black",
      str_detect(race, regex("asian", ignore_case = TRUE)) ~ "Asian",
      str_detect(race, regex("more than one", ignore_case = TRUE)) ~ "Multiple",
      is.na(race) | race == "" ~ "Unknown",
      TRUE ~ "Other"
    )
  ) %>%
  select(person_id, race_group)

# =========================================================
# 4) PPI LIFESTYLE FOR 33,402
# =========================================================
sql_ppi_33402 <- "
WITH cohort AS (
  SELECT person_id
  FROM UNNEST(@ids) AS person_id
),
ppi AS (
  SELECT
    o.person_id,
    o.observation_date,
    q.concept_name AS question,
    a.concept_name AS answer
  FROM observation o
  JOIN concept q
    ON o.observation_concept_id = q.concept_id
  LEFT JOIN concept a
    ON o.value_as_concept_id = a.concept_id
  WHERE o.person_id IN (SELECT person_id FROM cohort)
    AND (
      LOWER(q.concept_name) LIKE '%income%' OR
      LOWER(q.concept_name) LIKE '%household income%' OR
      LOWER(q.concept_name) LIKE '%alcohol%' OR
      LOWER(q.concept_name) LIKE '%how often do you have a drink%' OR
      LOWER(q.concept_name) LIKE '%smoke%' OR
      LOWER(q.concept_name) LIKE '%tobacco%'
    )
)
SELECT *
FROM ppi
"

job_ppi_33402 <- bq_dataset_query(
  cdr_ds,
  sql_ppi_33402,
  billing = proj,
  parameters = list(ids = person_ids_33402)
)

ppi_raw_33402 <- bq_table_download(
  job_ppi_33402,
  n_max = Inf,
  page_size = 50000
)

ppi_income_33402 <- ppi_raw_33402 %>%
  filter(str_detect(str_to_lower(question), "income")) %>%
  filter(!is.na(answer)) %>%
  group_by(person_id) %>%
  arrange(observation_date) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  mutate(answer_lower = str_to_lower(answer)) %>%
  transmute(
    person_id,
    income_cat = case_when(
      str_detect(answer_lower, "0k 10k")   |
        str_detect(answer_lower, "10k 25k")  |
        str_detect(answer_lower, "25k 35k")  ~ "Low",
      str_detect(answer_lower, "35k 50k")    ~ "Low–Mid",
      str_detect(answer_lower, "50k 75k")  |
        str_detect(answer_lower, "75k 100k") ~ "Mid",
      str_detect(answer_lower, "100k 150k") |
        str_detect(answer_lower, "150k 200k") |
        str_detect(answer_lower, "200k")      ~ "High",
      TRUE ~ "Unknown"
    )
  )

ppi_alcohol_33402 <- ppi_raw_33402 %>%
  filter(str_to_lower(question) == "how often do you have a drink containing alcohol") %>%
  filter(!is.na(answer)) %>%
  group_by(person_id) %>%
  arrange(observation_date) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  mutate(answer_lower = str_to_lower(answer)) %>%
  transmute(
    person_id,
    alcohol_cat = case_when(
      str_detect(answer_lower, "never") ~ "Never",
      str_detect(answer_lower, "monthly or less") ~ "Occasional",
      str_detect(answer_lower, "2[- ]4 times a month") ~ "Occasional",
      str_detect(answer_lower, "2[- ]3 times a week") ~ "Regular",
      str_detect(answer_lower, "4 or more.*week") ~ "Regular",
      TRUE ~ "Unknown"
    )
  )

ppi_smoking_raw_33402 <- ppi_raw_33402 %>%
  filter(
    str_detect(str_to_lower(question), "smok") |
      str_detect(str_to_lower(question), "tobacco")
  )

ppi_smoking_33402 <- ppi_smoking_raw_33402 %>%
  group_by(person_id) %>%
  arrange(observation_date) %>%
  slice_tail(n = 1) %>%
  ungroup() %>%
  mutate(
    answer_lower = str_to_lower(answer),
    question_lower = str_to_lower(question)
  ) %>%
  transmute(
    person_id,
    smoking_cat = case_when(
      str_detect(answer_lower, "no, never") |
        answer_lower == "no" |
        str_detect(answer_lower, "non-user") ~ "Never",
      str_detect(answer_lower, "ex-smoker") |
        str_detect(answer_lower, "former") |
        str_detect(answer_lower, "used to") |
        str_detect(answer_lower, "quit") |
        str_detect(answer_lower, "stopped") ~ "Former",
      (
        str_detect(answer_lower, "yes") &
          str_detect(question_lower, "current")
      ) |
        str_detect(answer_lower, "current") |
        str_detect(answer_lower, "every day") |
        str_detect(answer_lower, "some day") |
        str_detect(answer_lower, "smokes now") |
        str_detect(answer_lower, "tobacco or its derivatives user") ~ "Current",
      TRUE ~ "Unknown"
    )
  )

# =========================================================
# 5) SLEEP FOR 33,402
# =========================================================
sleep_daily_job_33402 <- bq_dataset_query(
  cdr_ds,
  "
  SELECT
    person_id,
    sleep_date,
    is_main_sleep,
    minute_in_bed,
    minute_asleep,
    minute_after_wakeup,
    minute_awake,
    minute_restless
  FROM ds_sleep_daily_summary
  WHERE person_id IN UNNEST(@ids)
  ",
  billing = proj,
  parameters = list(ids = person_ids_33402)
)

sleep_daily_33402_raw <- bq_table_download(sleep_daily_job_33402)

sleep_daily_33402 <- sleep_daily_33402_raw %>%
  filter(is_main_sleep == "true") %>%
  group_by(person_id, sleep_date) %>%
  summarise(
    night_in_bed_min = sum(minute_in_bed, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  group_by(person_id) %>%
  summarise(
    median_sleep_min = median(night_in_bed_min, na.rm = TRUE),
    mean_sleep_min   = mean(night_in_bed_min, na.rm = TRUE),
    n_nights_sleep   = n(),
    .groups = "drop"
  ) %>%
  mutate(
    median_sleep_hours = median_sleep_min / 60,
    mean_sleep_hours   = mean_sleep_min / 60
  )

# =========================================================
# 6) ACTIVITY SUMMARY FEATURES FOR 33,402
# =========================================================
activity_daily_33402_raw <- activity_summary %>%
  mutate(person_id = as.integer(person_id)) %>%
  filter(person_id %in% person_ids_33402)

activity_summary_33402 <- activity_daily_33402_raw %>%
  group_by(person_id) %>%
  summarise(
    median_steps = median(steps, na.rm = TRUE),
    median_light_min = median(lightly_active_minutes, na.rm = TRUE),
    median_moderate_min = median(fairly_active_minutes, na.rm = TRUE),
    median_vigorous_min = median(very_active_minutes, na.rm = TRUE),
    .groups = "drop"
  )

# =========================================================
# 7) FINAL 33,402 COVARIATE TABLE
# =========================================================
covars_33402 <- base_33402 %>%
  left_join(demo_33402, by = "person_id") %>%
  left_join(race_33402, by = "person_id") %>%
  left_join(ppi_income_33402, by = "person_id") %>%
  left_join(ppi_alcohol_33402, by = "person_id") %>%
  left_join(ppi_smoking_33402, by = "person_id") %>%
  left_join(sleep_daily_33402, by = "person_id") %>%
  left_join(activity_summary_33402, by = "person_id") %>%
  mutate(
    sex = as.character(sex),
    sex[is.na(sex)] <- "Unknown",
    sex = factor(sex, levels = c("Female", "Male", "Other/Unknown", "Unknown")),

    race_group = as.character(race_group),
    race_group[is.na(race_group)] <- "Unknown",
    race_group = factor(
      race_group,
      levels = c("Asian", "Black", "Multiple", "Other", "White", "Unknown")
    ),

    income_cat = as.character(income_cat),
    income_cat[is.na(income_cat)] <- "Unknown",
    income_cat = factor(
      income_cat,
      levels = c("High", "Low", "Low–Mid", "Mid", "Unknown")
    ),

    alcohol_cat = as.character(alcohol_cat),
    alcohol_cat[is.na(alcohol_cat)] <- "Unknown",
    alcohol_cat = factor(
      alcohol_cat,
      levels = c("Never", "Occasional", "Regular", "Unknown")
    ),

    smoking_cat = as.character(smoking_cat),
    smoking_cat[is.na(smoking_cat)] <- "Unknown",
    smoking_cat = factor(
      smoking_cat,
      levels = c("Current", "Former", "Never", "Unknown")
    )
  )

saveRDS(covars_33402, "covars_33402.rds")

cat("Saved covars_33402.rds\n")
cat("N rows in covars_33402:", nrow(covars_33402), "\n")

# =========================================================
# 8) INCLUDED VS EXCLUDED TABLE 1 DATASET
# =========================================================
t1_df <- covars_33402 %>%
  mutate(
    cohort_group = if_else(
      person_id %in% ids_16979$person_id,
      "Included",
      "Excluded"
    ),
    cohort_group = factor(cohort_group, levels = c("Included", "Excluded"))
  )

cat("Included N =", sum(t1_df$cohort_group == "Included"), "\n")
cat("Excluded N =", sum(t1_df$cohort_group == "Excluded"), "\n")

# =========================================================
# 9) HELPERS FOR INCLUDED VS EXCLUDED TABLE 1
# =========================================================
make_cont_row_2grp <- function(df, var, label, digits = 1) {
  by_grp <- df %>%
    group_by(cohort_group) %>%
    summarise(
      mean = mean(.data[[var]], na.rm = TRUE),
      sd   = sd(.data[[var]],   na.rm = TRUE),
      .groups = "drop"
    )

  fmt <- function(m, s) {
    if (length(m) == 0 || is.na(m) || is.na(s)) return(NA_character_)
    sprintf(paste0("%.", digits, "f ± %.", digits, "f"), m, s)
  }

  val_inc <- fmt(
    by_grp$mean[by_grp$cohort_group == "Included"],
    by_grp$sd[by_grp$cohort_group == "Included"]
  )
  val_exc <- fmt(
    by_grp$mean[by_grp$cohort_group == "Excluded"],
    by_grp$sd[by_grp$cohort_group == "Excluded"]
  )

  p <- tryCatch(
    t.test(df[[var]] ~ df$cohort_group)$p.value,
    error = function(e) NA_real_
  )

  tibble::tibble(
    Variable = label,
    Included = val_inc,
    Excluded = val_exc,
    p_value  = ifelse(is.na(p), NA, signif(p, 3))
  )
}

make_cat_row_2grp <- function(df, var, level_value, label) {
  s <- df %>%
    group_by(cohort_group) %>%
    summarise(
      n     = sum(.data[[var]] == level_value, na.rm = TRUE),
      denom = n(),
      pct   = 100 * n / denom,
      .groups = "drop"
    )

  fmt <- function(n, p) {
    if (length(n) == 0 || is.na(n) || is.na(p)) return(NA_character_)
    sprintf("%d (%.1f%%)", n, p)
  }

  val_inc <- fmt(
    s$n[s$cohort_group == "Included"],
    s$pct[s$cohort_group == "Included"]
  )
  val_exc <- fmt(
    s$n[s$cohort_group == "Excluded"],
    s$pct[s$cohort_group == "Excluded"]
  )

  tbl <- table(df[[var]], df$cohort_group)
  p <- if (all(dim(tbl) > 1)) chisq.test(tbl)$p.value else NA_real_

  tibble::tibble(
    Variable = label,
    Included = val_inc,
    Excluded = val_exc,
    p_value  = ifelse(is.na(p), NA, signif(p, 3))
  )
}

# =========================================================
# 10) BUILD TABLE 1
# =========================================================
table1_included_vs_excluded_16979 <- bind_rows(
  make_cont_row_2grp(t1_df, "age",                 "Age (years)",                  digits = 1),

  make_cat_row_2grp(t1_df, "sex", "Female", "Sex at birth: Female"),
  make_cat_row_2grp(t1_df, "sex", "Male",   "Sex at birth: Male"),

  make_cat_row_2grp(t1_df, "race_group", "Asian",    "Race: Asian"),
  make_cat_row_2grp(t1_df, "race_group", "Black",    "Race: Black"),
  make_cat_row_2grp(t1_df, "race_group", "Multiple", "Race: Multiple (≥2 races reported)"),
  make_cat_row_2grp(t1_df, "race_group", "Other",    "Race: Other"),
  make_cat_row_2grp(t1_df, "race_group", "White",    "Race: White"),

  make_cat_row_2grp(t1_df, "income_cat", "High",    "Income: High (≥$100k)"),
  make_cat_row_2grp(t1_df, "income_cat", "Low",     "Income: Low (<$25k)"),
  make_cat_row_2grp(t1_df, "income_cat", "Low–Mid", "Income: Low–Mid (~$25–49k)"),
  make_cat_row_2grp(t1_df, "income_cat", "Mid",     "Income: Mid (~$50–99k)"),

  make_cat_row_2grp(t1_df, "alcohol_cat", "Never",
                    "Alcohol use: Never"),
  make_cat_row_2grp(t1_df, "alcohol_cat", "Occasional",
                    "Alcohol use: Occasional (e.g., ≤1–3 drinks/week)"),
  make_cat_row_2grp(t1_df, "alcohol_cat", "Regular",
                    "Alcohol use: Regular (e.g., ≥4 drinks/week)"),

  make_cat_row_2grp(t1_df, "smoking_cat", "Current", "Smoking: Current"),
  make_cat_row_2grp(t1_df, "smoking_cat", "Former",  "Smoking: Former"),
  make_cat_row_2grp(t1_df, "smoking_cat", "Never",   "Smoking: Never"),

  make_cont_row_2grp(t1_df, "median_sleep_hours",  "Sleep duration (hours/night)", digits = 1),
  make_cont_row_2grp(t1_df, "median_steps",        "Steps (median/day)",           digits = 1),
  make_cont_row_2grp(t1_df, "median_light_min",    "Light activity (min/day)",     digits = 1),
  make_cont_row_2grp(t1_df, "median_moderate_min", "Moderate activity (min/day)",  digits = 1),
  make_cont_row_2grp(t1_df, "median_vigorous_min", "Vigorous activity (min/day)",  digits = 1)
)

print(table1_included_vs_excluded_16979, n = nrow(table1_included_vs_excluded_16979))
View(table1_included_vs_excluded_16979)

# =========================================================
# 11) EXPORT
# =========================================================
write.csv(
  table1_included_vs_excluded_16979,
  "table1_included_vs_excluded_16979.csv",
  row.names = FALSE
)

write_xlsx(
  list(Table1_16979 = table1_included_vs_excluded_16979),
  path = "table1_included_vs_excluded_16979.xlsx"
)

cat("Saved table1_included_vs_excluded_16979.csv and .xlsx\n")



# (orphan snippet removed — corrected recode is below, using exact ^female$/^male$ match)

demo_33402 <- demo_raw_33402 %>%
  mutate(
    birth_date = case_when(
      !is.na(birth_datetime) ~ as.Date(birth_datetime),
      !is.na(year_of_birth)  ~ as.Date(paste0(year_of_birth, "-07-01")),
      TRUE                   ~ NA_Date_
    ),
    age = as.numeric(difftime(index_date, birth_date, units = "days")) / 365.25,
    gender_name_lower = str_to_lower(gender_name),
    sex = case_when(
      str_detect(gender_name_lower, "^female$") ~ "Female",
      str_detect(gender_name_lower, "^male$")   ~ "Male",
      TRUE ~ "Other/Unknown"
    )
  ) %>%
  select(person_id, age, sex)

covars_33402
t1_df
table1_included_vs_excluded_16979

table(demo_33402$sex, useNA = "ifany")

make_cat_row_2grp <- function(df, var, level_value, label) {
  df2 <- df %>%
    filter(!is.na(.data[[var]]), !is.na(cohort_group)) %>%
    mutate(var_clean = droplevels(factor(.data[[var]])))

  s <- df2 %>%
    group_by(cohort_group) %>%
    summarise(
      n     = sum(var_clean == level_value, na.rm = TRUE),
      denom = n(),
      pct   = 100 * n / denom,
      .groups = "drop"
    )

  fmt <- function(n, p) {
    if (length(n) == 0 || is.na(n) || is.na(p)) return(NA_character_)
    sprintf("%d (%.1f%%)", n, p)
  }

  val_inc <- fmt(
    s$n[s$cohort_group == "Included"],
    s$pct[s$cohort_group == "Included"]
  )
  val_exc <- fmt(
    s$n[s$cohort_group == "Excluded"],
    s$pct[s$cohort_group == "Excluded"]
  )

  tbl <- table(df2$var_clean, df2$cohort_group)

  p <- tryCatch(
    if (all(dim(tbl) > 1) && all(rowSums(tbl) > 0) && all(colSums(tbl) > 0)) {
      chisq.test(tbl)$p.value
    } else {
      NA_real_
    },
    error = function(e) NA_real_
  )

  tibble::tibble(
    Variable = label,
    Included = val_inc,
    Excluded = val_exc,
    p_value  = ifelse(is.na(p), NA, signif(p, 3))
  )
}
table1_included_vs_excluded_16979 <- bind_rows(
  make_cont_row_2grp(t1_df, "age",                 "Age (years)",                  digits = 1),

  make_cat_row_2grp(t1_df, "sex", "Female", "Sex at birth: Female"),
  make_cat_row_2grp(t1_df, "sex", "Male",   "Sex at birth: Male"),

  make_cat_row_2grp(t1_df, "race_group", "Asian",    "Race: Asian"),
  make_cat_row_2grp(t1_df, "race_group", "Black",    "Race: Black"),
  make_cat_row_2grp(t1_df, "race_group", "Multiple", "Race: Multiple (≥2 races reported)"),
  make_cat_row_2grp(t1_df, "race_group", "Other",    "Race: Other"),
  make_cat_row_2grp(t1_df, "race_group", "White",    "Race: White"),

  make_cat_row_2grp(t1_df, "income_cat", "High",    "Income: High (≥$100k)"),
  make_cat_row_2grp(t1_df, "income_cat", "Low",     "Income: Low (<$25k)"),
  make_cat_row_2grp(t1_df, "income_cat", "Low–Mid", "Income: Low–Mid (~$25–49k)"),
  make_cat_row_2grp(t1_df, "income_cat", "Mid",     "Income: Mid (~$50–99k)"),

  make_cat_row_2grp(t1_df, "alcohol_cat", "Never",
                    "Alcohol use: Never"),
  make_cat_row_2grp(t1_df, "alcohol_cat", "Occasional",
                    "Alcohol use: Occasional (e.g., ≤1–3 drinks/week)"),
  make_cat_row_2grp(t1_df, "alcohol_cat", "Regular",
                    "Alcohol use: Regular (e.g., ≥4 drinks/week)"),

  make_cat_row_2grp(t1_df, "smoking_cat", "Current", "Smoking: Current"),
  make_cat_row_2grp(t1_df, "smoking_cat", "Former",  "Smoking: Former"),
  make_cat_row_2grp(t1_df, "smoking_cat", "Never",   "Smoking: Never"),

  make_cont_row_2grp(t1_df, "median_sleep_hours",  "Sleep duration (hours/night)", digits = 1),
  make_cont_row_2grp(t1_df, "median_steps",        "Steps (median/day)",           digits = 1),
  make_cont_row_2grp(t1_df, "median_light_min",    "Light activity (min/day)",     digits = 1),
  make_cont_row_2grp(t1_df, "median_moderate_min", "Moderate activity (min/day)",  digits = 1),
  make_cont_row_2grp(t1_df, "median_vigorous_min", "Vigorous activity (min/day)",  digits = 1)
)

print(table1_included_vs_excluded_16979, n = nrow(table1_included_vs_excluded_16979))




```

## Step 18: Code for Table 2	(3 Clusters)

```{r}
library(dplyr)
library(tidyr)
library(writexl)

# =========================================================
# 1) PREP TABLE 2 DATA
# =========================================================
t2_df <- covars_16979 %>%
  mutate(
    cluster3_label = factor(
      as.character(cluster_label),
      levels = c("Evening", "Morning", "Daytime")
    ),

    sex = as.character(sex),
    sex[is.na(sex)] <- "Unknown",
    sex = factor(sex, levels = c("Female", "Male", "Other/Unknown", "Unknown")),

    race_group = as.character(race_group),
    race_group[is.na(race_group)] <- "Unknown",
    race_group = factor(
      race_group,
      levels = c("Asian", "Black", "Multiple", "Other", "White", "Unknown")
    ),

    income_cat = as.character(income_cat),
    income_cat[is.na(income_cat)] <- "Unknown",
    income_cat = factor(
      income_cat,
      levels = c("High", "Low", "Low–Mid", "Mid", "Unknown")
    ),

    alcohol_cat = as.character(alcohol_cat),
    alcohol_cat[is.na(alcohol_cat)] <- "Unknown",
    alcohol_cat = factor(
      alcohol_cat,
      levels = c("Never", "Occasional", "Regular", "Unknown")
    ),

    smoking_cat = as.character(smoking_cat),
    smoking_cat[is.na(smoking_cat)] <- "Unknown",
    smoking_cat = factor(
      smoking_cat,
      levels = c("Current", "Former", "Never", "Unknown")
    )
  )

cat("N in t2_df =", nrow(t2_df), "\n")
table(t2_df$cluster3_label, useNA = "ifany")



make_cont_row_3grp <- function(df, var, label, digits = 1) {
  by_grp <- df %>%
    group_by(cluster3_label) %>%
    summarise(
      mean = mean(.data[[var]], na.rm = TRUE),
      sd   = sd(.data[[var]],   na.rm = TRUE),
      .groups = "drop"
    )

  fmt <- function(m, s) {
    if (length(m) == 0 || is.na(m) || is.na(s)) return(NA_character_)
    sprintf(paste0("%.", digits, "f ± %.", digits, "f"), m, s)
  }

  val_evening <- fmt(
    by_grp$mean[by_grp$cluster3_label == "Evening"],
    by_grp$sd[by_grp$cluster3_label == "Evening"]
  )
  val_morning <- fmt(
    by_grp$mean[by_grp$cluster3_label == "Morning"],
    by_grp$sd[by_grp$cluster3_label == "Morning"]
  )
  val_daytime <- fmt(
    by_grp$mean[by_grp$cluster3_label == "Daytime"],
    by_grp$sd[by_grp$cluster3_label == "Daytime"]
  )

  p <- tryCatch(
    summary(aov(df[[var]] ~ df$cluster3_label))[[1]][["Pr(>F)"]][1],
    error = function(e) NA_real_
  )

  tibble::tibble(
    Variable = label,
    Evening  = val_evening,
    Morning  = val_morning,
    Daytime  = val_daytime,
    pvalue   = ifelse(is.na(p), NA, signif(p, 3))
  )
}

make_cat_row_3grp <- function(df, var, level_value, label) {
  df2 <- df %>%
    filter(!is.na(.data[[var]]), !is.na(cluster3_label)) %>%
    mutate(var_clean = droplevels(factor(.data[[var]])))

  s <- df2 %>%
    group_by(cluster3_label) %>%
    summarise(
      n     = sum(var_clean == level_value, na.rm = TRUE),
      denom = n(),
      pct   = 100 * n / denom,
      .groups = "drop"
    )

  fmt <- function(n, p) {
    if (length(n) == 0 || is.na(n) || is.na(p)) return(NA_character_)
    sprintf("%d (%.1f%%)", n, p)
  }

  val_evening <- fmt(
    s$n[s$cluster3_label == "Evening"],
    s$pct[s$cluster3_label == "Evening"]
  )
  val_morning <- fmt(
    s$n[s$cluster3_label == "Morning"],
    s$pct[s$cluster3_label == "Morning"]
  )
  val_daytime <- fmt(
    s$n[s$cluster3_label == "Daytime"],
    s$pct[s$cluster3_label == "Daytime"]
  )

  tbl <- table(df2$var_clean, df2$cluster3_label)

  p <- tryCatch(
    if (all(dim(tbl) > 1) && all(rowSums(tbl) > 0) && all(colSums(tbl) > 0)) {
      chisq.test(tbl)$p.value
    } else {
      NA_real_
    },
    error = function(e) NA_real_
  )

  tibble::tibble(
    Variable = label,
    Evening  = val_evening,
    Morning  = val_morning,
    Daytime  = val_daytime,
    pvalue   = ifelse(is.na(p), NA, signif(p, 3))
  )
}

table2_16979 <- bind_rows(
  make_cont_row_3grp(t2_df, "age",                 "Age (years)",                  digits = 1),

  make_cat_row_3grp(t2_df, "sex", "Female", "Sex: Female"),
  make_cat_row_3grp(t2_df, "sex", "Male",   "Sex: Male"),

  make_cat_row_3grp(t2_df, "race_group", "Asian",    "Race: Asian"),
  make_cat_row_3grp(t2_df, "race_group", "Black",    "Race: Black"),
  make_cat_row_3grp(t2_df, "race_group", "Multiple", "Race: Multiple (≥2 races reported)"),
  make_cat_row_3grp(t2_df, "race_group", "Other",    "Race: Other"),
  make_cat_row_3grp(t2_df, "race_group", "White",    "Race: White"),

  make_cat_row_3grp(t2_df, "income_cat", "High",    "Income: High (≥$100k)"),
  make_cat_row_3grp(t2_df, "income_cat", "Low",     "Income: Low (<$25k)"),
  make_cat_row_3grp(t2_df, "income_cat", "Low–Mid", "Income: Low–Mid (~$25–49k)"),
  make_cat_row_3grp(t2_df, "income_cat", "Mid",     "Income: Mid (~$50–99k)"),

  make_cat_row_3grp(t2_df, "alcohol_cat", "Never",
                    "Alcohol use: Never"),
  make_cat_row_3grp(t2_df, "alcohol_cat", "Occasional",
                    "Alcohol use: Occasional (e.g., ≤1–3 drinks/week)"),
  make_cat_row_3grp(t2_df, "alcohol_cat", "Regular",
                    "Alcohol use: Regular (e.g., ≥4 drinks/week)"),

  make_cat_row_3grp(t2_df, "smoking_cat", "Current", "Smoking: Current"),
  make_cat_row_3grp(t2_df, "smoking_cat", "Former",  "Smoking: Former"),
  make_cat_row_3grp(t2_df, "smoking_cat", "Never",   "Smoking: Never"),

  make_cont_row_3grp(t2_df, "median_sleep_hours",  "Sleep duration (hours/night)", digits = 1),
  make_cont_row_3grp(t2_df, "median_steps",        "Steps (median/day)",           digits = 1),
  make_cont_row_3grp(t2_df, "median_light_min",    "Light activity (min/day)",     digits = 1),
  make_cont_row_3grp(t2_df, "median_moderate_min", "Moderate activity (min/day)",  digits = 1),
  make_cont_row_3grp(t2_df, "median_vigorous_min", "Vigorous activity (min/day)",  digits = 1)
)

print(table2_16979, n = nrow(table2_16979))
View(table2_16979)

#To Fix Sex

demo_16979 <- demo_raw_16979 %>%
  mutate(
    birth_date = case_when(
      !is.na(birth_datetime) ~ as.Date(birth_datetime),
      !is.na(year_of_birth)  ~ as.Date(paste0(year_of_birth, "-07-01")),
      TRUE                   ~ NA_Date_
    ),
    age = as.numeric(difftime(index_date, birth_date, units = "days")) / 365.25,
    gender_name_lower = str_to_lower(gender_name),
    sex = case_when(
      gender_name_lower == "female" ~ "Female",
      gender_name_lower == "male"   ~ "Male",
      TRUE ~ "Other/Unknown"
    )
  ) %>%
  select(person_id, age, sex)

table(demo_16979$sex, useNA = "ifany")


covars_16979 <- base_16979 %>%
  left_join(demo_16979, by = "person_id") %>%
  left_join(bmi_16979 %>% select(person_id, bmi_index), by = "person_id") %>%
  left_join(ppi_income_16979, by = "person_id") %>%
  left_join(ppi_alcohol_16979, by = "person_id") %>%
  left_join(ppi_smoking_16979, by = "person_id") %>%
  left_join(race_16979, by = "person_id") %>%
  left_join(sleep_daily_16979, by = "person_id") %>%
  left_join(activity_summary_16979, by = "person_id") %>%
  mutate(
    cluster = factor(cluster),
    cluster_label = factor(cluster_label, levels = c("Morning", "Daytime", "Evening")),
    sex = as.character(sex),
    sex[is.na(sex)] <- "Unknown",
    sex = factor(sex, levels = c("Female", "Male", "Other/Unknown", "Unknown")),
    race_group = factor(race_group),
    income_cat = factor(income_cat),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

table(covars_16979$sex, useNA = "ifany")

t2_df <- covars_16979 %>%
  mutate(
    cluster3_label = factor(
      as.character(cluster_label),
      levels = c("Evening", "Morning", "Daytime")
    ),

    sex = as.character(sex),
    sex[is.na(sex)] <- "Unknown",
    sex = factor(sex, levels = c("Female", "Male", "Other/Unknown", "Unknown")),

    race_group = as.character(race_group),
    race_group[is.na(race_group)] <- "Unknown",
    race_group = factor(
      race_group,
      levels = c("Asian", "Black", "Multiple", "Other", "White", "Unknown")
    ),

    income_cat = as.character(income_cat),
    income_cat[is.na(income_cat)] <- "Unknown",
    income_cat = factor(
      income_cat,
      levels = c("High", "Low", "Low–Mid", "Mid", "Unknown")
    ),

    alcohol_cat = as.character(alcohol_cat),
    alcohol_cat[is.na(alcohol_cat)] <- "Unknown",
    alcohol_cat = factor(
      alcohol_cat,
      levels = c("Never", "Occasional", "Regular", "Unknown")
    ),

    smoking_cat = as.character(smoking_cat),
    smoking_cat[is.na(smoking_cat)] <- "Unknown",
    smoking_cat = factor(
      smoking_cat,
      levels = c("Current", "Former", "Never", "Unknown")
    )
  )

table(t2_df$sex, t2_df$cluster3_label, useNA = "ifany")

table2_16979 <- bind_rows(
  make_cont_row_3grp(t2_df, "age",                 "Age (years)",                  digits = 1),

  make_cat_row_3grp(t2_df, "sex", "Female", "Sex: Female"),
  make_cat_row_3grp(t2_df, "sex", "Male",   "Sex: Male"),

  make_cat_row_3grp(t2_df, "race_group", "Asian",    "Race: Asian"),
  make_cat_row_3grp(t2_df, "race_group", "Black",    "Race: Black"),
  make_cat_row_3grp(t2_df, "race_group", "Multiple", "Race: Multiple (≥2 races reported)"),
  make_cat_row_3grp(t2_df, "race_group", "Other",    "Race: Other"),
  make_cat_row_3grp(t2_df, "race_group", "White",    "Race: White"),

  make_cat_row_3grp(t2_df, "income_cat", "High",    "Income: High (≥$100k)"),
  make_cat_row_3grp(t2_df, "income_cat", "Low",     "Income: Low (<$25k)"),
  make_cat_row_3grp(t2_df, "income_cat", "Low–Mid", "Income: Low–Mid (~$25–49k)"),
  make_cat_row_3grp(t2_df, "income_cat", "Mid",     "Income: Mid (~$50–99k)"),

  make_cat_row_3grp(t2_df, "alcohol_cat", "Never",
                    "Alcohol use: Never"),
  make_cat_row_3grp(t2_df, "alcohol_cat", "Occasional",
                    "Alcohol use: Occasional (e.g., ≤1–3 drinks/week)"),
  make_cat_row_3grp(t2_df, "alcohol_cat", "Regular",
                    "Alcohol use: Regular (e.g., ≥4 drinks/week)"),

  make_cat_row_3grp(t2_df, "smoking_cat", "Current", "Smoking: Current"),
  make_cat_row_3grp(t2_df, "smoking_cat", "Former",  "Smoking: Former"),
  make_cat_row_3grp(t2_df, "smoking_cat", "Never",   "Smoking: Never"),

  make_cont_row_3grp(t2_df, "median_sleep_hours",  "Sleep duration (hours/night)", digits = 1),
  make_cont_row_3grp(t2_df, "median_steps",        "Steps (median/day)",           digits = 1),
  make_cont_row_3grp(t2_df, "median_light_min",    "Light activity (min/day)",     digits = 1),
  make_cont_row_3grp(t2_df, "median_moderate_min", "Moderate activity (min/day)",  digits = 1),
  make_cont_row_3grp(t2_df, "median_vigorous_min", "Vigorous activity (min/day)",  digits = 1)
)

print(table2_16979, n = nrow(table2_16979))
View(table2_16979)


write.csv(table2_16979, "table2_baseline_by_cluster_16979.csv", row.names = FALSE)

write_xlsx(
  list(Table2_16979 = table2_16979),
  path = "table2_baseline_by_cluster_16979.xlsx"
)

cat("Saved table2_baseline_by_cluster_16979.csv and .xlsx\n")

```

## Step 19: Prevalence Forest Plots (Fig 2)

```{r}
library(dplyr)
library(ggplot2)
library(stringr)
library(tidyr)

# Start from Model 3 results table that already has "OR (95% CI)"
df_plot <- model3_results_16979 %>%
  mutate(
    condition = case_when(
      outcome == "Hypertension"   ~ "Hypertension",
      outcome == "Hyperlipidemia" ~ "Hyperlipidemia",
      outcome == "Diabetes"       ~ "Diabetes",
      outcome == "Obesity"        ~ "Obesity",
      outcome == "CAD"            ~ "CAD",
      outcome == "AFib"           ~ "AFib",
      TRUE ~ as.character(outcome)
    ),
    group = case_when(
      comparison == "Morning vs Daytime" ~ "Morning",
      comparison == "Evening vs Daytime" ~ "Evening",
      TRUE ~ comparison
    ),
    or_ci = `OR (95% CI)`
  ) %>%
  extract(
    or_ci,
    into = c("OR", "lower", "upper"),
    regex = "([0-9.]+) \\(([0-9.]+)[–-]([0-9.]+)\\)",
    remove = FALSE
  ) %>%
  mutate(
    OR = as.numeric(OR),
    lower = as.numeric(lower),
    upper = as.numeric(upper)
  ) %>%
  select(condition, group, OR, lower, upper)

# Add Daytime reference row at OR = 1 for every condition
daytime_rows <- tibble(
  condition = unique(df_plot$condition),
  group = "Daytime",
  OR = 1,
  lower = 1,
  upper = 1
)

df_plot <- bind_rows(df_plot, daytime_rows) %>%
  mutate(
    condition = factor(
      condition,
      levels = c("Hypertension", "Hyperlipidemia", "Diabetes", "Obesity", "CAD", "AFib")
    ),
    group = factor(group, levels = c("Evening", "Daytime", "Morning"))
  )

lab_map <- c(
  "Hypertension"   = "Hypertension ",
  "Hyperlipidemia" = "Hyperlipidemia ",
  "Diabetes"       = "Diabetes ",
  "Obesity"        = "Obesity ",
  "CAD"            = "Coronary artery disease",
  "AFib"           = "Atrial fibrillation"
)

p <- ggplot(df_plot, aes(x = OR, y = group)) +
  geom_vline(xintercept = 1, linetype = "dashed") +
  geom_pointrange(aes(xmin = lower, xmax = upper)) +
  scale_x_log10() +
  facet_wrap(
    ~ condition,
    ncol = 3,
    labeller = as_labeller(lab_map)
  ) +
  labs(
    x = "Odds ratio",
    y = " "
  ) +
  theme_minimal()

p

ggsave(
  "Forest_prev_model3_16979_doublecol.pdf",
  plot = p,
  width = 7.2,
  height = 5.0,
  units = "in",
  device = cairo_pdf
)

```

## Step 20: Hour-by-hour

```{r}
library(dplyr)
library(lubridate)
library(tidyr)
library(purrr)
library(ggplot2)

# =========================================================
# 1) Restrict exercise blocks to the 16,979 cohort
# =========================================================
ids_16979 <- covars_16979$person_id

blocks_1y_16979 <- exercise_blocks_all %>%
  mutate(person_id = as.integer(person_id)) %>%
  filter(person_id %in% ids_16979) %>%
  mutate(
    hour_start = hour(block_start_time)
  )

# quick check
blocks_1y_16979 %>%
  count(hour_start) %>%
  arrange(hour_start)


# =========================================================
# 2) Count sessions by person x hour
# =========================================================
per_hour_counts <- blocks_1y_16979 %>%
  group_by(person_id, hour_start) %>%
  summarise(
    n_sessions_hour = n(),
    .groups = "drop"
  )

# =========================================================
# 3) Total sessions per person
# =========================================================
per_person_totals <- per_hour_counts %>%
  group_by(person_id) %>%
  summarise(
    total_sessions = sum(n_sessions_hour),
    .groups = "drop"
  )

# =========================================================
# 4) % of sessions in each hour for each person
# =========================================================
hour_pct_long <- per_hour_counts %>%
  left_join(per_person_totals, by = "person_id") %>%
  mutate(
    pct_sessions = n_sessions_hour / total_sessions
  )

hour_pct_long %>%
  arrange(person_id, hour_start) %>%
  head()


# =========================================================
# 5) Wide hourly feature table
# =========================================================
hour_pct_wide <- hour_pct_long %>%
  mutate(
    hour_label = sprintf("pct_hr_%02d", hour_start)
  ) %>%
  select(person_id, hour_label, pct_sessions) %>%
  pivot_wider(
    names_from = hour_label,
    values_from = pct_sessions,
    values_fill = 0
  )

glimpse(hour_pct_wide)

# sanity check: should sum to ~1 per person
hour_pct_wide %>%
  mutate(total_pct = rowSums(select(., starts_with("pct_hr_")))) %>%
  summarise(
    mean_total = mean(total_pct),
    min_total  = min(total_pct),
    max_total  = max(total_pct)
  )

# =========================================================
# 6) Build prevalence analysis dataset for 16,979
# =========================================================
prev_16979 <- covars_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      transmute(
        person_id,
        htn_prev = htn_prevalent,
        hld_prev = hld_prevalent,
        dm_prev  = dm_prevalent,
        ob_prev  = obesity_prevalent,
        cad_prev = cad_prevalent,
        af_prev  = afib_prevalent
      ),
    by = "person_id"
  )

prev_hour_16979 <- prev_16979 %>%
  inner_join(hour_pct_wide, by = "person_id")

glimpse(prev_hour_16979)
nrow(prev_hour_16979)
length(unique(prev_hour_16979$person_id))

hour_vars <- sprintf("pct_hr_%02d", 0:23)

fit_hour_prev <- function(outcome, hour_var, data, adjust_bmi = TRUE) {
  covars <- c(
    "age", "sex", "race_group", "income_cat", "alcohol_cat", "smoking_cat",
    "median_sleep_hours", "total_exercise_10k"
  )

  if (adjust_bmi) {
    covars <- c(covars, "bmi_index")
  }

  vars_needed <- c(outcome, hour_var, covars)

  df_use <- data %>%
    select(all_of(vars_needed)) %>%
    tidyr::drop_na()

  form_str <- paste0(
    outcome, " ~ I(10 * ", hour_var, ") + ",
    paste(covars, collapse = " + ")
  )

  model <- glm(as.formula(form_str), data = df_use, family = binomial())

  term <- paste0("I(10 * ", hour_var, ")")
  coefs <- summary(model)$coefficients

  beta  <- coefs[term, "Estimate"]
  se    <- coefs[term, "Std. Error"]
  pval  <- coefs[term, "Pr(>|z|)"]

  z     <- 1.96
  OR    <- exp(beta)
  lower <- exp(beta - z * se)
  upper <- exp(beta + z * se)

  tibble::tibble(
    outcome = outcome,
    hour    = as.integer(sub("pct_hr_", "", hour_var)),
    OR      = OR,
    lower   = lower,
    upper   = upper,
    p       = pval
  )
}


hour_vars <- sprintf("pct_hr_%02d", 0:23)

fit_hour_prev <- function(outcome, hour_var, data) {
  covars <- c(
    "age", "sex", "race_group", "income_cat", "alcohol_cat", "smoking_cat",
    "median_sleep_hours", "total_exercise_10k"
  )

  vars_needed <- c(outcome, hour_var, covars)

  df_use <- data %>%
    select(all_of(vars_needed)) %>%
    tidyr::drop_na()

  form_str <- paste0(
    outcome, " ~ I(10 * ", hour_var, ") + ",
    paste(covars, collapse = " + ")
  )

  model <- glm(as.formula(form_str), data = df_use, family = binomial())

  term <- paste0("I(10 * ", hour_var, ")")
  coefs <- summary(model)$coefficients

  beta  <- coefs[term, "Estimate"]
  se    <- coefs[term, "Std. Error"]
  pval  <- coefs[term, "Pr(>|z|)"]

  z     <- 1.96
  OR    <- exp(beta)
  lower <- exp(beta - z * se)
  upper <- exp(beta + z * se)

  tibble::tibble(
    outcome = outcome,
    hour    = as.integer(sub("pct_hr_", "", hour_var)),
    OR      = OR,
    lower   = lower,
    upper   = upper,
    p       = pval
  )
}

htn_hour_effects <- map_dfr(
  hour_vars,
  ~ fit_hour_prev("htn_prev", .x, prev_hour_16979)
)

hld_hour_effects <- map_dfr(
  hour_vars,
  ~ fit_hour_prev("hld_prev", .x, prev_hour_16979)
)

dm_hour_effects <- map_dfr(
  hour_vars,
  ~ fit_hour_prev("dm_prev", .x, prev_hour_16979)
)

ob_hour_effects <- map_dfr(
  hour_vars,
  ~ fit_hour_prev("ob_prev", .x, prev_hour_16979)
)

cad_hour_effects <- map_dfr(
  hour_vars,
  ~ fit_hour_prev("cad_prev", .x, prev_hour_16979)
)

afib_hour_effects <- map_dfr(
  hour_vars,
  ~ fit_hour_prev("af_prev", .x, prev_hour_16979)
)

hour_all_effects_16979 <- bind_rows(
  htn_hour_effects %>% mutate(condition = "Hypertension"),
  hld_hour_effects %>% mutate(condition = "Hyperlipidemia"),
  dm_hour_effects  %>% mutate(condition = "Diabetes"),
  ob_hour_effects  %>% mutate(condition = "Obesity"),
  cad_hour_effects %>% mutate(condition = "CAD"),
  afib_hour_effects %>% mutate(condition = "AFib")
)

library(ggplot2)
library(dplyr)

plot_vertical_hour_effects_panel <- function(effects_df, main_title) {

  BASE_FAMILY <- "Arial"
  BASE_SIZE   <- 7
  TITLE_SIZE  <- 8
  STRIP_SIZE  <- 7
  AXIS_X_SIZE <- 6

  df_plot <- effects_df %>%
    mutate(
      hour_label = sprintf("%02d:00–%02d:00", hour, (hour + 1) %% 24),
      hour_label = factor(
        hour_label,
        levels = sprintf("%02d:00–%02d:00", 0:23, (1:24) %% 24)
      ),
      condition = factor(
        as.character(condition),
        levels = c("Hypertension", "Hyperlipidemia", "Diabetes", "Obesity", "CAD", "AFib")
      )
    )

  lab_map <- setNames(levels(df_plot$condition), levels(df_plot$condition))
  lab_map["CAD"]  <- "Coronary artery disease"
  lab_map["AFib"] <- "Atrial fibrillation"

  fig <- ggplot(df_plot, aes(x = hour_label, y = OR)) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.5) +
    geom_pointrange(aes(ymin = lower, ymax = upper), linewidth = 0.5, fatten = 1.4) +
    scale_y_log10(
      breaks = c(0.5, 0.75, 1, 1.5, 2),
      labels = c("0.5", "0.75", "1", "1.5", "2")
    ) +
    facet_wrap(~ condition, ncol = 3, labeller = as_labeller(lab_map)) +
    labs(
      x = "Hour of day",
      y = "Odds ratio per 10 percentage-point higher share\nof sessions starting in this hour"
    ) +
    theme_minimal(base_family = BASE_FAMILY, base_size = BASE_SIZE) +
    theme(
      text = element_text(family = BASE_FAMILY),
      plot.title = element_text(size = TITLE_SIZE, face = "plain"),
      strip.text = element_text(size = STRIP_SIZE, face = "plain"),
      axis.title = element_text(size = BASE_SIZE),
      axis.text  = element_text(size = BASE_SIZE),
      axis.text.x = element_text(size = AXIS_X_SIZE, angle = 90, vjust = 0.5, hjust = 1),
      panel.grid.minor = element_blank(),
      plot.margin = margin(4, 6, 4, 6, unit = "pt")
    )

  fig
}

p <- plot_vertical_hour_effects_panel(
  hour_all_effects_16979,
  "Prevalent disease vs. exercise timing (16,979 cohort)"
)

p

ggsave(
  "HourEffects_panel_16979_doublecol.pdf",
  plot = p,
  width = 7.2,
  height = 5.2,
  units = "in",
  device = cairo_pdf
)
```

## Step 20: Negative Controls

```{r}
Just use negative control documents
Negative-control benign skin composite
ICD-10-CM: D22, D22.0, D22.1, D22.2, D22.3, D22.4, D22.5, D22.6, D22.7, D22.8, D22.9
ICD-9-CM: 216, 2160, 2161, 2162, 2163, 2164, 2165, 2166, 2167, 2168, 2169 
ICD-10-CM: L82, L82.0, L82.1
ICD-9-CM: 70219 
ICD-10-CM: D23, D23.0, D23.1, D23.2, D23.3, D23.4, D23.5, D23.6, D23.7, D23.9
icd_myopia
 "H52.1"  "H52.10" "H52.11" "H52.12" "H52.13" "367.1"


```

## Step 21: Sex stratified models

```{r}
library(dplyr)
library(tidyr)
library(purrr)
library(broom)
library(stringr)

# uses:
#   prev_hour_16979
#   hour_vars = sprintf("pct_hr_%02d", 0:23)
# expected prevalence outcomes in prev_hour_16979:
#   htn_prev, hld_prev, dm_prev, ob_prev, cad_prev, af_prev

fmt_or_ci <- function(est, low, high) {
  sprintf("%.2f (%.2f–%.2f)", est, low, high)
}

fit_hour_prev_sex_16979 <- function(df, outcome_var, hour_var) {
  make_clean <- function(dat) {
    dat %>%
      filter(
        !is.na(.data[[outcome_var]]),
        !is.na(.data[[hour_var]]),
        !is.na(sex),
        !is.na(age),
        !is.na(race_group),
        !is.na(income_cat),
        !is.na(alcohol_cat),
        !is.na(smoking_cat),
        !is.na(median_sleep_hours),
        !is.na(total_exercise_10k)
      ) %>%
      mutate(
        sex = droplevels(factor(sex)),
        race_group = droplevels(factor(race_group)),
        income_cat = droplevels(factor(income_cat)),
        alcohol_cat = droplevels(factor(alcohol_cat)),
        smoking_cat = droplevels(factor(smoking_cat))
      )
  }

  df_f <- df %>% filter(sex == "Female") %>% make_clean()
  df_m <- df %>% filter(sex == "Male") %>% make_clean()
  df_i <- df %>% make_clean()

  fml <- as.formula(
    paste0(
      outcome_var, " ~ I(10 * ", hour_var, ") + ",
      "age + race_group + income_cat + alcohol_cat + smoking_cat + ",
      "median_sleep_hours + total_exercise_10k"
    )
  )

  fml_int <- as.formula(
    paste0(
      outcome_var, " ~ I(10 * ", hour_var, ") * sex + ",
      "age + race_group + income_cat + alcohol_cat + smoking_cat + ",
      "median_sleep_hours + total_exercise_10k"
    )
  )

  fit_f <- glm(fml, data = df_f, family = binomial)
  fit_m <- glm(fml, data = df_m, family = binomial)
  fit_i <- glm(fml_int, data = df_i, family = binomial)

  term_main <- paste0("I(10 * ", hour_var, ")")
  term_int1 <- paste0("I(10 * ", hour_var, "):sexMale")
  term_int2 <- paste0("sexMale:I(10 * ", hour_var, ")")

  tidy_f <- tidy(fit_f, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == term_main)

  tidy_m <- tidy(fit_m, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == term_main)

  tidy_i <- tidy(fit_i, exponentiate = FALSE, conf.int = FALSE) %>%
    filter(term %in% c(term_int1, term_int2))

  tibble(
    `OR CI Female` = fmt_or_ci(tidy_f$estimate, tidy_f$conf.low, tidy_f$conf.high),
    `p Female` = tidy_f$p.value,
    `OR CI Male` = fmt_or_ci(tidy_m$estimate, tidy_m$conf.low, tidy_m$conf.high),
    `p Male` = tidy_m$p.value,
    `p interaction` = tidy_i$p.value
  )
}

run_condition_hours_sex_16979 <- function(df, outcome_var, condition_name) {
  bind_rows(
    lapply(0:23, function(h) {
      hour_var <- sprintf("pct_hr_%02d", h)
      hour_label <- sprintf("%02d:00–%02d:00", h, (h + 1) %% 24)

      fit_hour_prev_sex_16979(df, outcome_var, hour_var) %>%
        mutate(
          Condition = condition_name,
          `Hour label` = hour_label,
          .before = 1
        )
    })
  )
}




sex_hour_table_16979 <- bind_rows(
  run_condition_hours_sex_16979(prev_hour_16979, "htn_prev", "Hypertension"),
  run_condition_hours_sex_16979(prev_hour_16979, "hld_prev", "Hyperlipidemia"),
  run_condition_hours_sex_16979(prev_hour_16979, "dm_prev",  "Diabetes"),
  run_condition_hours_sex_16979(prev_hour_16979, "ob_prev",  "Obesity"),
  run_condition_hours_sex_16979(prev_hour_16979, "cad_prev", "CAD"),
  run_condition_hours_sex_16979(prev_hour_16979, "af_prev",  "AFib")
) %>%
  mutate(
    `p interaction Benjamini–Hochberg all` =
      p.adjust(`p interaction`, method = "BH")
  )

print(sex_hour_table_16979, n = 20, width = Inf)
View(sex_hour_table_16979)


write.csv(
  sex_hour_table_16979,
  "supplemental_table3_sex_hourly_16979.csv",
  row.names = FALSE
)

if (!requireNamespace("writexl", quietly = TRUE)) install.packages("writexl")
library(writexl)

write_xlsx(
  list(Supplemental_Table_3_16979 = sex_hour_table_16979),
  path = "supplemental_table3_sex_hourly_16979.xlsx"
)

cat("Saved supplemental_table3_sex_hourly_16979.csv and .xlsx\n")

```

## Step 22: Morning vs Evening Incidence

```{r}
make_cox_morning_vs_evening <- function(df, prevalent_var, event_date_var) {
  cox_df <- df %>%
    filter(.data[[prevalent_var]] == 0L) %>%
    filter(cluster_label %in% c("Morning", "Evening")) %>%
    mutate(
      event_date = .data[[event_date_var]],
      follow_end = pmin(event_date, last_ehr_date, na.rm = TRUE),
      time_days = as.numeric(follow_end - index_date),
      event = if_else(
        !is.na(event_date) & !is.na(last_ehr_date) & event_date <= last_ehr_date,
        1L, 0L
      )
    ) %>%
    filter(
      !is.na(time_days),
      time_days > 0,
      !is.na(event),
      !is.na(cluster_label),
      !is.na(age),
      !is.na(sex),
      !is.na(race_group),
      !is.na(income_cat),
      !is.na(alcohol_cat),
      !is.na(smoking_cat),
      !is.na(median_sleep_hours),
      !is.na(total_exercise_10k)
    ) %>%
    mutate(
      cluster_label = factor(cluster_label, levels = c("Evening", "Morning")),
      sex = factor(sex),
      race_group = factor(race_group),
      income_cat = factor(income_cat),
      alcohol_cat = factor(alcohol_cat),
      smoking_cat = factor(smoking_cat)
    )

  fit <- coxph(
    Surv(time_days, event) ~
      cluster_label + age + sex + race_group +
      income_cat + alcohol_cat + smoking_cat +
      median_sleep_hours + total_exercise_10k,
    data = cox_df
  )

  list(data = cox_df, fit = fit)
}


extract_morning_vs_evening <- function(fit_obj, outcome_name) {
  broom::tidy(fit_obj, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "cluster_labelMorning") %>%
    transmute(
      outcome = outcome_name,
      comparison = "Morning vs Evening",
      HR = estimate,
      CI_low = conf.low,
      CI_high = conf.high,
      p_value = p.value
    )
}


fit_htn_me <- make_cox_morning_vs_evening(inc_16979, "htn_prevalent", "htn_outcome_date")
fit_hld_me <- make_cox_morning_vs_evening(inc_16979, "hld_prevalent", "hld_outcome_date")
fit_dm_me  <- make_cox_morning_vs_evening(inc_16979, "dm_prevalent", "dm_outcome_date")
fit_ob_me  <- make_cox_morning_vs_evening(inc_16979, "obesity_prevalent", "obesity_outcome_date")
fit_cad_me <- make_cox_morning_vs_evening(inc_16979, "cad_prevalent", "cad_outcome_date")
fit_af_me  <- make_cox_morning_vs_evening(inc_16979, "afib_prevalent", "afib_outcome_date")

incident_morning_vs_evening <- bind_rows(
  extract_morning_vs_evening(fit_htn_me$fit, "Hypertension"),
  extract_morning_vs_evening(fit_hld_me$fit, "Hyperlipidemia"),
  extract_morning_vs_evening(fit_dm_me$fit,  "Diabetes"),
  extract_morning_vs_evening(fit_ob_me$fit,  "Obesity"),
  extract_morning_vs_evening(fit_cad_me$fit, "CAD"),
  extract_morning_vs_evening(fit_af_me$fit,  "AFib")
)

print(incident_morning_vs_evening)
View(incident_morning_vs_evening)


```

## Step 23: High Income Exercisers Prev and Inc

```{r}
library(dplyr)

# =========================================================
# 1) Restrict 16,979 cohort to HIGH INCOME only
# =========================================================
high_income_16979 <- covars_16979 %>%
  filter(income_cat == "High")

cat("N high-income participants:", nrow(high_income_16979), "\n")

# how many in each cluster
high_income_16979 %>%
  count(cluster_label) %>%
  arrange(factor(cluster_label, levels = c("Morning", "Daytime", "Evening")))



# =========================================================
# 2) HIGH-INCOME PREVALENCE DATASET
# =========================================================
prev_high_income_16979 <- high_income_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prev = htn_prevalent,
        hld_prev = hld_prevalent,
        dm_prev  = dm_prevalent,
        ob_prev  = obesity_prevalent,
        cad_prev = cad_prevalent,
        af_prev  = afib_prevalent
      ),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening")),
    sex = factor(sex),
    race_group = factor(race_group),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

cat("N high-income prevalence dataset:", nrow(prev_high_income_16979), "\n")


library(broom)
library(stringr)

# =========================================================
# 3) HELPER: HIGH-INCOME MODEL 3 PREVALENCE
#    (income omitted because cohort is restricted to High only)
# =========================================================
fit_prev_model_high_income <- function(df, outcome_var) {
  fml <- as.formula(
    paste0(
      outcome_var,
      " ~ cluster_label + age + sex + race_group + ",
      "alcohol_cat + smoking_cat + median_sleep_hours + total_exercise_10k"
    )
  )

  df_clean <- df %>%
    filter(!is.na(.data[[outcome_var]])) %>%
    tidyr::drop_na(
      cluster_label, age, sex, race_group,
      alcohol_cat, smoking_cat, median_sleep_hours, total_exercise_10k
    )

  glm(fml, data = df_clean, family = binomial)
}

extract_cluster_or_high_income <- function(fit, outcome_name) {
  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(str_detect(term, "^cluster_label")) %>%
    mutate(
      comparison = case_when(
        term == "cluster_labelMorning" ~ "Morning vs Daytime",
        term == "cluster_labelEvening" ~ "Evening vs Daytime",
        TRUE ~ term
      ),
      outcome = outcome_name,
      `OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high)
    ) %>%
    select(outcome, comparison, `OR (95% CI)`, p_value = p.value)
}

# =========================================================
# 4) HIGH-INCOME MODEL 3 PREVALENCE RESULTS
# =========================================================
model3_prev_high_income_16979 <- bind_rows(
  extract_cluster_or_high_income(
    fit_prev_model_high_income(prev_high_income_16979, "htn_prev"),
    "Hypertension"
  ),
  extract_cluster_or_high_income(
    fit_prev_model_high_income(prev_high_income_16979, "hld_prev"),
    "Hyperlipidemia"
  ),
  extract_cluster_or_high_income(
    fit_prev_model_high_income(prev_high_income_16979, "dm_prev"),
    "Diabetes"
  ),
  extract_cluster_or_high_income(
    fit_prev_model_high_income(prev_high_income_16979, "ob_prev"),
    "Obesity"
  ),
  extract_cluster_or_high_income(
    fit_prev_model_high_income(prev_high_income_16979, "cad_prev"),
    "CAD"
  ),
  extract_cluster_or_high_income(
    fit_prev_model_high_income(prev_high_income_16979, "af_prev"),
    "AFib"
  )
)

print(model3_prev_high_income_16979)
View(model3_prev_high_income_16979)

# =========================================================
# 5) HIGH-INCOME INCIDENCE DATASET
# =========================================================
inc_high_income_16979 <- high_income_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prevalent, htn_outcome_date,
        hld_prevalent, hld_outcome_date,
        dm_prevalent, dm_outcome_date,
        obesity_prevalent, obesity_outcome_date,
        cad_prevalent, cad_outcome_date,
        afib_prevalent, afib_outcome_date
      ),
    by = "person_id"
  ) %>%
  left_join(
    followup_16979 %>% select(person_id, index_date, last_ehr_date),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening")),
    sex = factor(sex),
    race_group = factor(race_group),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

cat("N high-income incidence dataset:", nrow(inc_high_income_16979), "\n")

library(survival)

# =========================================================
# 6) HELPER: HIGH-INCOME MODEL 3 INCIDENCE
#    (income omitted because cohort is restricted to High only)
# =========================================================
make_cox_model3_high_income <- function(df, prevalent_var, event_date_var) {
  cox_df <- df %>%
    filter(.data[[prevalent_var]] == 0L) %>%
    mutate(
      event_date = .data[[event_date_var]],
      follow_end = pmin(event_date, last_ehr_date, na.rm = TRUE),
      time_days = as.numeric(follow_end - index_date),
      event = if_else(
        !is.na(event_date) & !is.na(last_ehr_date) & event_date <= last_ehr_date,
        1L, 0L
      )
    ) %>%
    filter(
      !is.na(time_days),
      time_days > 0,
      !is.na(event),
      !is.na(cluster_label),
      !is.na(age),
      !is.na(sex),
      !is.na(race_group),
      !is.na(alcohol_cat),
      !is.na(smoking_cat),
      !is.na(median_sleep_hours),
      !is.na(total_exercise_10k)
    ) %>%
    mutate(
      cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening"))
    )

  fit <- coxph(
    Surv(time_days, event) ~
      cluster_label + age + sex + race_group +
      alcohol_cat + smoking_cat +
      median_sleep_hours + total_exercise_10k,
    data = cox_df
  )

  list(data = cox_df, fit = fit)
}

extract_cox_cluster_high_income <- function(fit_obj, outcome_name) {
  tidy(fit_obj, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(str_detect(term, "^cluster_label")) %>%
    mutate(
      comparison = case_when(
        term == "cluster_labelMorning" ~ "Morning vs Daytime",
        term == "cluster_labelEvening" ~ "Evening vs Daytime",
        TRUE ~ term
      ),
      outcome = outcome_name,
      `HR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high)
    ) %>%
    select(outcome, comparison, `HR (95% CI)`, p_value = p.value)
}

# =========================================================
# 7) HIGH-INCOME MODEL 3 INCIDENCE RESULTS
# =========================================================
fit_htn_hi <- make_cox_model3_high_income(inc_high_income_16979, "htn_prevalent", "htn_outcome_date")
fit_hld_hi <- make_cox_model3_high_income(inc_high_income_16979, "hld_prevalent", "hld_outcome_date")
fit_dm_hi  <- make_cox_model3_high_income(inc_high_income_16979, "dm_prevalent", "dm_outcome_date")
fit_ob_hi  <- make_cox_model3_high_income(inc_high_income_16979, "obesity_prevalent", "obesity_outcome_date")
fit_cad_hi <- make_cox_model3_high_income(inc_high_income_16979, "cad_prevalent", "cad_outcome_date")
fit_af_hi  <- make_cox_model3_high_income(inc_high_income_16979, "afib_prevalent", "afib_outcome_date")

model3_inc_high_income_16979 <- bind_rows(
  extract_cox_cluster_high_income(fit_htn_hi$fit, "Hypertension"),
  extract_cox_cluster_high_income(fit_hld_hi$fit, "Hyperlipidemia"),
  extract_cox_cluster_high_income(fit_dm_hi$fit,  "Diabetes"),
  extract_cox_cluster_high_income(fit_ob_hi$fit,  "Obesity"),
  extract_cox_cluster_high_income(fit_cad_hi$fit, "CAD"),
  extract_cox_cluster_high_income(fit_af_hi$fit,  "AFib")
)

print(model3_inc_high_income_16979)
View(model3_inc_high_income_16979)



```

## Step 24: MVPA Top 33% Exercisers Prev and Inc

```{r}
library(dplyr)

# start from your 16,979 cohort table
mvpa_16979 <- covars_16979 %>%
  filter(!is.na(fitbit_mvpa_min_1y))

# find cutoff for top 33%
mvpa_cutoff_67 <- quantile(mvpa_16979$fitbit_mvpa_min_1y, 0.67, na.rm = TRUE)

cat("67th percentile cutoff for fitbit_mvpa_min_1y:", mvpa_cutoff_67, "\n")

# keep only top 33%
top33_mvpa_16979 <- mvpa_16979 %>%
  filter(fitbit_mvpa_min_1y >= mvpa_cutoff_67)

cat("N in top 33% MVPA subset:", nrow(top33_mvpa_16979), "\n")

# how many in each cluster
top33_mvpa_16979 %>%
  count(cluster_label) %>%
  arrange(factor(cluster_label, levels = c("Morning", "Daytime", "Evening")))

library(dplyr)

# =========================================================
# 1) CHECK TOP 33% MVPA SUBSET
# =========================================================
cat("N in top 33% MVPA subset:", nrow(top33_mvpa_16979), "\n")

top33_mvpa_16979 %>%
  count(cluster_label) %>%
  arrange(factor(cluster_label, levels = c("Morning", "Daytime", "Evening")))

# =========================================================
# 2) TOP 33% MVPA PREVALENCE DATASET
# =========================================================
prev_top33_mvpa_16979 <- top33_mvpa_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prev = htn_prevalent,
        hld_prev = hld_prevalent,
        dm_prev  = dm_prevalent,
        ob_prev  = obesity_prevalent,
        cad_prev = cad_prevalent,
        af_prev  = afib_prevalent
      ),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening")),
    sex = factor(sex),
    race_group = factor(race_group),
    income_cat = factor(income_cat),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

cat("N top33 prevalence dataset:", nrow(prev_top33_mvpa_16979), "\n")

library(broom)
library(stringr)
library(tidyr)

# =========================================================
# 3) HELPER: TOP 33% MVPA MODEL 3 PREVALENCE
# =========================================================
fit_prev_model_top33 <- function(df, outcome_var) {
  fml <- as.formula(
    paste0(
      outcome_var,
      " ~ cluster_label + age + sex + race_group + ",
      "income_cat + alcohol_cat + smoking_cat + ",
      "median_sleep_hours + total_exercise_10k"
    )
  )

  df_clean <- df %>%
    filter(!is.na(.data[[outcome_var]])) %>%
    drop_na(
      cluster_label, age, sex, race_group,
      income_cat, alcohol_cat, smoking_cat,
      median_sleep_hours, total_exercise_10k
    )

  glm(fml, data = df_clean, family = binomial)
}

extract_cluster_or_top33 <- function(fit, outcome_name) {
  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(str_detect(term, "^cluster_label")) %>%
    mutate(
      comparison = case_when(
        term == "cluster_labelMorning" ~ "Morning vs Daytime",
        term == "cluster_labelEvening" ~ "Evening vs Daytime",
        TRUE ~ term
      ),
      outcome = outcome_name,
      `OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high)
    ) %>%
    select(outcome, comparison, `OR (95% CI)`, p_value = p.value)
}

# =========================================================
# 4) TOP 33% MVPA MODEL 3 PREVALENCE RESULTS
# =========================================================
model3_prev_top33_mvpa_16979 <- bind_rows(
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "htn_prev"),
    "Hypertension"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "hld_prev"),
    "Hyperlipidemia"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "dm_prev"),
    "Diabetes"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "ob_prev"),
    "Obesity"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "cad_prev"),
    "CAD"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "af_prev"),
    "AFib"
  )
)

print(model3_prev_top33_mvpa_16979)
View(model3_prev_top33_mvpa_16979)

# =========================================================
# 4) TOP 33% MVPA MODEL 3 PREVALENCE RESULTS
# =========================================================
model3_prev_top33_mvpa_16979 <- bind_rows(
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "htn_prev"),
    "Hypertension"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "hld_prev"),
    "Hyperlipidemia"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "dm_prev"),
    "Diabetes"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "ob_prev"),
    "Obesity"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "cad_prev"),
    "CAD"
  ),
  extract_cluster_or_top33(
    fit_prev_model_top33(prev_top33_mvpa_16979, "af_prev"),
    "AFib"
  )
)

print(model3_prev_top33_mvpa_16979)
View(model3_prev_top33_mvpa_16979)

# =========================================================
# 5) TOP 33% MVPA INCIDENCE DATASET
# =========================================================
inc_top33_mvpa_16979 <- top33_mvpa_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prevalent, htn_outcome_date,
        hld_prevalent, hld_outcome_date,
        dm_prevalent, dm_outcome_date,
        obesity_prevalent, obesity_outcome_date,
        cad_prevalent, cad_outcome_date,
        afib_prevalent, afib_outcome_date
      ),
    by = "person_id"
  ) %>%
  left_join(
    followup_16979 %>% select(person_id, index_date, last_ehr_date),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening")),
    sex = factor(sex),
    race_group = factor(race_group),
    income_cat = factor(income_cat),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

cat("N top33 incidence dataset:", nrow(inc_top33_mvpa_16979), "\n")

library(survival)

# =========================================================
# 6) HELPER: TOP 33% MVPA MODEL 3 INCIDENCE
# =========================================================
make_cox_model3_top33 <- function(df, prevalent_var, event_date_var) {
  cox_df <- df %>%
    filter(.data[[prevalent_var]] == 0L) %>%
    mutate(
      event_date = .data[[event_date_var]],
      follow_end = pmin(event_date, last_ehr_date, na.rm = TRUE),
      time_days = as.numeric(follow_end - index_date),
      event = if_else(
        !is.na(event_date) & !is.na(last_ehr_date) & event_date <= last_ehr_date,
        1L, 0L
      )
    ) %>%
    filter(
      !is.na(time_days),
      time_days > 0,
      !is.na(event),
      !is.na(cluster_label),
      !is.na(age),
      !is.na(sex),
      !is.na(race_group),
      !is.na(income_cat),
      !is.na(alcohol_cat),
      !is.na(smoking_cat),
      !is.na(median_sleep_hours),
      !is.na(total_exercise_10k)
    ) %>%
    mutate(
      cluster_label = factor(cluster_label, levels = c("Daytime", "Morning", "Evening"))
    )

  fit <- coxph(
    Surv(time_days, event) ~
      cluster_label + age + sex + race_group +
      income_cat + alcohol_cat + smoking_cat +
      median_sleep_hours + total_exercise_10k,
    data = cox_df
  )

  list(data = cox_df, fit = fit)
}

extract_cox_cluster_top33 <- function(fit_obj, outcome_name) {
  tidy(fit_obj, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(str_detect(term, "^cluster_label")) %>%
    mutate(
      comparison = case_when(
        term == "cluster_labelMorning" ~ "Morning vs Daytime",
        term == "cluster_labelEvening" ~ "Evening vs Daytime",
        TRUE ~ term
      ),
      outcome = outcome_name,
      `HR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high)
    ) %>%
    select(outcome, comparison, `HR (95% CI)`, p_value = p.value)
}

# =========================================================
# 7) TOP 33% MVPA MODEL 3 INCIDENCE RESULTS
# =========================================================
fit_htn_top33 <- make_cox_model3_top33(inc_top33_mvpa_16979, "htn_prevalent", "htn_outcome_date")
fit_hld_top33 <- make_cox_model3_top33(inc_top33_mvpa_16979, "hld_prevalent", "hld_outcome_date")
fit_dm_top33  <- make_cox_model3_top33(inc_top33_mvpa_16979, "dm_prevalent", "dm_outcome_date")
fit_ob_top33  <- make_cox_model3_top33(inc_top33_mvpa_16979, "obesity_prevalent", "obesity_outcome_date")
fit_cad_top33 <- make_cox_model3_top33(inc_top33_mvpa_16979, "cad_prevalent", "cad_outcome_date")
fit_af_top33  <- make_cox_model3_top33(inc_top33_mvpa_16979, "afib_prevalent", "afib_outcome_date")

model3_inc_top33_mvpa_16979 <- bind_rows(
  extract_cox_cluster_top33(fit_htn_top33$fit, "Hypertension"),
  extract_cox_cluster_top33(fit_hld_top33$fit, "Hyperlipidemia"),
  extract_cox_cluster_top33(fit_dm_top33$fit,  "Diabetes"),
  extract_cox_cluster_top33(fit_ob_top33$fit,  "Obesity"),
  extract_cox_cluster_top33(fit_cad_top33$fit, "CAD"),
  extract_cox_cluster_top33(fit_af_top33$fit,  "AFib")
)

print(model3_inc_top33_mvpa_16979)
View(model3_inc_top33_mvpa_16979)


```

## Step 24: High Income Exercisers Prev and Inc Morning vs Evening

```{r}
library(dplyr)

# =========================================================
# 1) HIGH-INCOME + MORNING/EVENING ONLY
# =========================================================
high_income_me_16979 <- covars_16979 %>%
  filter(
    income_cat == "High",
    cluster_label %in% c("Morning", "Evening")
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Evening", "Morning"))
  )

cat("N high-income Morning/Evening subset:", nrow(high_income_me_16979), "\n")
table(high_income_me_16979$cluster_label)


library(broom)
library(stringr)
library(tidyr)

# =========================================================
# 3) HELPER: PREVALENCE MODEL 3, MORNING VS EVENING
#    income omitted because all are High income
# =========================================================
fit_prev_model_high_income_me <- function(df, outcome_var) {
  fml <- as.formula(
    paste0(
      outcome_var,
      " ~ cluster_label + age + sex + race_group + ",
      "alcohol_cat + smoking_cat + median_sleep_hours + total_exercise_10k"
    )
  )

  df_clean <- df %>%
    filter(!is.na(.data[[outcome_var]])) %>%
    drop_na(
      cluster_label, age, sex, race_group,
      alcohol_cat, smoking_cat, median_sleep_hours, total_exercise_10k
    )

  glm(fml, data = df_clean, family = binomial)
}

extract_prev_me <- function(fit, outcome_name) {
  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "cluster_labelMorning") %>%
    transmute(
      outcome = outcome_name,
      comparison = "Morning vs Evening",
      `OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
      p_value = p.value
    )
}

# =========================================================
# 4) PREVALENCE RESULTS: HIGH-INCOME MORNING VS EVENING
# =========================================================
prev_high_income_me_results <- bind_rows(
  extract_prev_me(
    fit_prev_model_high_income_me(prev_high_income_me_16979, "htn_prev"),
    "Hypertension"
  ),
  extract_prev_me(
    fit_prev_model_high_income_me(prev_high_income_me_16979, "hld_prev"),
    "Hyperlipidemia"
  ),
  extract_prev_me(
    fit_prev_model_high_income_me(prev_high_income_me_16979, "dm_prev"),
    "Diabetes"
  ),
  extract_prev_me(
    fit_prev_model_high_income_me(prev_high_income_me_16979, "ob_prev"),
    "Obesity"
  ),
  extract_prev_me(
    fit_prev_model_high_income_me(prev_high_income_me_16979, "cad_prev"),
    "CAD"
  ),
  extract_prev_me(
    fit_prev_model_high_income_me(prev_high_income_me_16979, "af_prev"),
    "AFib"
  )
)

print(prev_high_income_me_results)
View(prev_high_income_me_results)

# =========================================================
# 5) INCIDENCE DATASET: HIGH-INCOME MORNING VS EVENING
# =========================================================
inc_high_income_me_16979 <- high_income_me_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prevalent, htn_outcome_date,
        hld_prevalent, hld_outcome_date,
        dm_prevalent, dm_outcome_date,
        obesity_prevalent, obesity_outcome_date,
        cad_prevalent, cad_outcome_date,
        afib_prevalent, afib_outcome_date
      ),
    by = "person_id"
  ) %>%
  left_join(
    followup_16979 %>% select(person_id, index_date, last_ehr_date),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Evening", "Morning")),
    sex = factor(sex),
    race_group = factor(race_group),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

cat("N incidence dataset:", nrow(inc_high_income_me_16979), "\n")

library(survival)

# =========================================================
# 6) HELPER: INCIDENCE MODEL 3, MORNING VS EVENING
#    income omitted because all are High income
# =========================================================
make_cox_model3_high_income_me <- function(df, prevalent_var, event_date_var) {
  cox_df <- df %>%
    filter(.data[[prevalent_var]] == 0L) %>%
    mutate(
      event_date = .data[[event_date_var]],
      follow_end = pmin(event_date, last_ehr_date, na.rm = TRUE),
      time_days = as.numeric(follow_end - index_date),
      event = if_else(
        !is.na(event_date) & !is.na(last_ehr_date) & event_date <= last_ehr_date,
        1L, 0L
      )
    ) %>%
    filter(
      !is.na(time_days),
      time_days > 0,
      !is.na(event),
      !is.na(cluster_label),
      !is.na(age),
      !is.na(sex),
      !is.na(race_group),
      !is.na(alcohol_cat),
      !is.na(smoking_cat),
      !is.na(median_sleep_hours),
      !is.na(total_exercise_10k)
    ) %>%
    mutate(
      cluster_label = factor(cluster_label, levels = c("Evening", "Morning"))
    )

  fit <- coxph(
    Surv(time_days, event) ~
      cluster_label + age + sex + race_group +
      alcohol_cat + smoking_cat +
      median_sleep_hours + total_exercise_10k,
    data = cox_df
  )

  list(data = cox_df, fit = fit)
}

extract_inc_me <- function(fit_obj, outcome_name) {
  tidy(fit_obj, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "cluster_labelMorning") %>%
    transmute(
      outcome = outcome_name,
      comparison = "Morning vs Evening",
      `HR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
      p_value = p.value
    )
}

# =========================================================
# 7) INCIDENCE RESULTS: HIGH-INCOME MORNING VS EVENING
# =========================================================
fit_htn_hi_me <- make_cox_model3_high_income_me(inc_high_income_me_16979, "htn_prevalent", "htn_outcome_date")
fit_hld_hi_me <- make_cox_model3_high_income_me(inc_high_income_me_16979, "hld_prevalent", "hld_outcome_date")
fit_dm_hi_me  <- make_cox_model3_high_income_me(inc_high_income_me_16979, "dm_prevalent", "dm_outcome_date")
fit_ob_hi_me  <- make_cox_model3_high_income_me(inc_high_income_me_16979, "obesity_prevalent", "obesity_outcome_date")
fit_cad_hi_me <- make_cox_model3_high_income_me(inc_high_income_me_16979, "cad_prevalent", "cad_outcome_date")
fit_af_hi_me  <- make_cox_model3_high_income_me(inc_high_income_me_16979, "afib_prevalent", "afib_outcome_date")

inc_high_income_me_results <- bind_rows(
  extract_inc_me(fit_htn_hi_me$fit, "Hypertension"),
  extract_inc_me(fit_hld_hi_me$fit, "Hyperlipidemia"),
  extract_inc_me(fit_dm_hi_me$fit,  "Diabetes"),
  extract_inc_me(fit_ob_hi_me$fit,  "Obesity"),
  extract_inc_me(fit_cad_hi_me$fit, "CAD"),
  extract_inc_me(fit_af_hi_me$fit,  "AFib")
)

print(inc_high_income_me_results)
View(inc_high_income_me_results)






```

## Step 24: MVPA Top 33% Exercisers Prev and Inc Morning vs Evening

```{r}
# =========================================================
# 5) INCIDENCE DATASET: TOP 33% MVPA MORNING VS EVENING
# =========================================================
inc_top33_mvpa_me_16979 <- top33_mvpa_me_16979 %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prevalent, htn_outcome_date,
        hld_prevalent, hld_outcome_date,
        dm_prevalent, dm_outcome_date,
        obesity_prevalent, obesity_outcome_date,
        cad_prevalent, cad_outcome_date,
        afib_prevalent, afib_outcome_date
      ),
    by = "person_id"
  ) %>%
  left_join(
    followup_16979 %>% select(person_id, index_date, last_ehr_date),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Evening", "Morning")),
    sex = factor(sex),
    race_group = factor(race_group),
    income_cat = factor(income_cat),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

cat("N incidence dataset:", nrow(inc_top33_mvpa_me_16979), "\n")

library(survival)

# =========================================================
# 6) HELPER: INCIDENCE MODEL 3, MORNING VS EVENING
# =========================================================
make_cox_model3_top33_me <- function(df, prevalent_var, event_date_var) {
  cox_df <- df %>%
    filter(.data[[prevalent_var]] == 0L) %>%
    mutate(
      event_date = .data[[event_date_var]],
      follow_end = pmin(event_date, last_ehr_date, na.rm = TRUE),
      time_days = as.numeric(follow_end - index_date),
      event = if_else(
        !is.na(event_date) & !is.na(last_ehr_date) & event_date <= last_ehr_date,
        1L, 0L
      )
    ) %>%
    filter(
      !is.na(time_days),
      time_days > 0,
      !is.na(event),
      !is.na(cluster_label),
      !is.na(age),
      !is.na(sex),
      !is.na(race_group),
      !is.na(income_cat),
      !is.na(alcohol_cat),
      !is.na(smoking_cat),
      !is.na(median_sleep_hours),
      !is.na(total_exercise_10k)
    ) %>%
    mutate(
      cluster_label = factor(cluster_label, levels = c("Evening", "Morning"))
    )

  fit <- coxph(
    Surv(time_days, event) ~
      cluster_label + age + sex + race_group +
      income_cat + alcohol_cat + smoking_cat +
      median_sleep_hours + total_exercise_10k,
    data = cox_df
  )

  list(data = cox_df, fit = fit)
}

extract_inc_top33_me <- function(fit_obj, outcome_name) {
  tidy(fit_obj, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "cluster_labelMorning") %>%
    transmute(
      outcome = outcome_name,
      comparison = "Morning vs Evening",
      `HR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
      p_value = p.value
    )
}

# =========================================================
# 7) INCIDENCE RESULTS: TOP 33% MVPA MORNING VS EVENING
# =========================================================
fit_htn_top33_me <- make_cox_model3_top33_me(inc_top33_mvpa_me_16979, "htn_prevalent", "htn_outcome_date")
fit_hld_top33_me <- make_cox_model3_top33_me(inc_top33_mvpa_me_16979, "hld_prevalent", "hld_outcome_date")
fit_dm_top33_me  <- make_cox_model3_top33_me(inc_top33_mvpa_me_16979, "dm_prevalent", "dm_outcome_date")
fit_ob_top33_me  <- make_cox_model3_top33_me(inc_top33_mvpa_me_16979, "obesity_prevalent", "obesity_outcome_date")
fit_cad_top33_me <- make_cox_model3_top33_me(inc_top33_mvpa_me_16979, "cad_prevalent", "cad_outcome_date")
fit_af_top33_me  <- make_cox_model3_top33_me(inc_top33_mvpa_me_16979, "afib_prevalent", "afib_outcome_date")

inc_top33_mvpa_me_results <- bind_rows(
  extract_inc_top33_me(fit_htn_top33_me$fit, "Hypertension"),
  extract_inc_top33_me(fit_hld_top33_me$fit, "Hyperlipidemia"),
  extract_inc_top33_me(fit_dm_top33_me$fit,  "Diabetes"),
  extract_inc_top33_me(fit_ob_top33_me$fit,  "Obesity"),
  extract_inc_top33_me(fit_cad_top33_me$fit, "CAD"),
  extract_inc_top33_me(fit_af_top33_me$fit,  "AFib")
)

print(inc_top33_mvpa_me_results)
View(inc_top33_mvpa_me_results)




```

## Step 25: Full Prev Morning vs Evening

```{r}
library(dplyr)

# =========================================================
# 1) FULL 16,979 COHORT: MORNING VS EVENING ONLY
# =========================================================
prev_me_16979 <- covars_16979 %>%
  filter(cluster_label %in% c("Morning", "Evening")) %>%
  left_join(
    outcomes_k3_icd %>%
      select(
        person_id,
        htn_prev = htn_prevalent,
        hld_prev = hld_prevalent,
        dm_prev  = dm_prevalent,
        ob_prev  = obesity_prevalent,
        cad_prev = cad_prevalent,
        af_prev  = afib_prevalent
      ),
    by = "person_id"
  ) %>%
  mutate(
    cluster_label = factor(cluster_label, levels = c("Evening", "Morning")),
    sex = factor(sex),
    race_group = factor(race_group),
    income_cat = factor(income_cat),
    alcohol_cat = factor(alcohol_cat),
    smoking_cat = factor(smoking_cat)
  )

cat("N Morning/Evening prevalence cohort:", nrow(prev_me_16979), "\n")
table(prev_me_16979$cluster_label)

library(broom)
library(stringr)
library(tidyr)

# =========================================================
# 2) HELPER TO FIT MORNING VS EVENING PREVALENCE MODELS
# =========================================================
fit_prev_me_model <- function(df, outcome_var, model_num) {

  rhs <- case_when(
    model_num == 1 ~ "cluster_label + age + sex",
    model_num == 2 ~ "cluster_label + age + sex + race_group + income_cat + alcohol_cat + smoking_cat",
    model_num == 3 ~ "cluster_label + age + sex + race_group + income_cat + alcohol_cat + smoking_cat + median_sleep_hours + total_exercise_10k"
  )

  fml <- as.formula(paste0(outcome_var, " ~ ", rhs))

  vars_needed <- all.vars(fml)

  df_clean <- df %>%
    filter(!is.na(.data[[outcome_var]])) %>%
    drop_na(all_of(vars_needed))

  glm(fml, data = df_clean, family = binomial)
}

extract_prev_me_model <- function(fit, outcome_name, model_name) {
  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "cluster_labelMorning") %>%
    transmute(
      model = model_name,
      outcome = outcome_name,
      comparison = "Morning vs Evening",
      `OR (95% CI)` = sprintf("%.2f (%.2f–%.2f)", estimate, conf.low, conf.high),
      p_value = p.value
    )
}

model1_prev_me_16979 <- bind_rows(
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "htn_prev", 1),
    "Hypertension", "Model 1"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "hld_prev", 1),
    "Hyperlipidemia", "Model 1"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "dm_prev", 1),
    "Diabetes", "Model 1"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "ob_prev", 1),
    "Obesity", "Model 1"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "cad_prev", 1),
    "CAD", "Model 1"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "af_prev", 1),
    "AFib", "Model 1"
  )
)

print(model1_prev_me_16979)

model2_prev_me_16979 <- bind_rows(
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "htn_prev", 2),
    "Hypertension", "Model 2"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "hld_prev", 2),
    "Hyperlipidemia", "Model 2"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "dm_prev", 2),
    "Diabetes", "Model 2"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "ob_prev", 2),
    "Obesity", "Model 2"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "cad_prev", 2),
    "CAD", "Model 2"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "af_prev", 2),
    "AFib", "Model 2"
  )
)

print(model2_prev_me_16979)

model3_prev_me_16979 <- bind_rows(
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "htn_prev", 3),
    "Hypertension", "Model 3"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "hld_prev", 3),
    "Hyperlipidemia", "Model 3"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "dm_prev", 3),
    "Diabetes", "Model 3"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "ob_prev", 3),
    "Obesity", "Model 3"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "cad_prev", 3),
    "CAD", "Model 3"
  ),
  extract_prev_me_model(
    fit_prev_me_model(prev_me_16979, "af_prev", 3),
    "AFib", "Model 3"
  )
)

print(model3_prev_me_16979)

prev_me_all_models_16979 <- bind_rows(
  model1_prev_me_16979,
  model2_prev_me_16979,
  model3_prev_me_16979
)

print(prev_me_all_models_16979, n = nrow(prev_me_all_models_16979))
View(prev_me_all_models_16979)

```

## Step 26: build the 33,402 cohort timing matrix and run the elbow method

```{r}
library(dplyr)
library(lubridate)
library(tidyr)
library(ggplot2)

stopifnot(exists("exercise_blocks_all"), exists("cohort_30d"))
set.seed(1)

# =========================================================
# 1) Current analytic IDs = pre-log55 cohort (33,402)
# =========================================================
ids_33402 <- cohort_30d %>%
  distinct(person_id) %>%
  mutate(person_id = as.integer(person_id)) %>%
  pull(person_id)

cat("Sample size (N):", length(ids_33402), "\n")


# =========================================================
# 2) Build person × 96-bin PERCENT matrix (0–100), missing bins = 0
# =========================================================
blocks_33402 <- exercise_blocks_all %>%
  transmute(
    person_id = as.integer(person_id),
    tod_bin   = hour(block_start_time) * 4L + (minute(block_start_time) %/% 15L)
  ) %>%
  filter(person_id %in% ids_33402)

person_bin_33402 <- blocks_33402 %>%
  count(person_id, tod_bin, name = "n") %>%
  group_by(person_id) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

all_bins_33402 <- tidyr::expand_grid(
  person_id = ids_33402,
  tod_bin = 0:95
)

X_df_full_33402 <- all_bins_33402 %>%
  left_join(person_bin_33402, by = c("person_id", "tod_bin")) %>%
  mutate(
    n = coalesce(n, 0L),
    pct = coalesce(pct, 0)
  )

mat_pct_33402 <- xtabs(pct ~ person_id + tod_bin, data = X_df_full_33402)
mat_pct_33402 <- mat_pct_33402[, as.character(0:95), drop = FALSE]

X_33402 <- matrix(
  as.numeric(mat_pct_33402),
  nrow = nrow(mat_pct_33402),
  ncol = ncol(mat_pct_33402)
)

stopifnot(all(is.finite(X_33402)))

cat("Matrix dimensions:", nrow(X_33402), "participants x", ncol(X_33402), "bins\n")

# =========================================================
# 3) Elbow: WSS for k = 1..15
# =========================================================
best_wss_k <- function(Xm, k, nstart = 3, iter.max = 100) {
  best <- Inf
  n <- nrow(Xm)

  for (s in 1:nstart) {
    centers <- Xm[sample.int(n, k), , drop = FALSE]
    km <- stats::kmeans(
      Xm,
      centers = centers,
      iter.max = iter.max,
      algorithm = "Lloyd"
    )
    if (km$tot.withinss < best) best <- km$tot.withinss
  }
  best
}

max_k <- 15
wss_33402 <- numeric(max_k)

for (k in 1:max_k) {
  cat("Running k =", k, "\n")
  wss_33402[k] <- best_wss_k(X_33402, k, nstart = 3, iter.max = 100)
}

# =========================================================
# 3) Elbow: WSS for k = 1..15
# =========================================================
best_wss_k <- function(Xm, k, nstart = 3, iter.max = 100) {
  best <- Inf
  n <- nrow(Xm)

  for (s in 1:nstart) {
    centers <- Xm[sample.int(n, k), , drop = FALSE]
    km <- stats::kmeans(
      Xm,
      centers = centers,
      iter.max = iter.max,
      algorithm = "Lloyd"
    )
    if (km$tot.withinss < best) best <- km$tot.withinss
  }
  best
}

max_k <- 15
wss_33402 <- numeric(max_k)

for (k in 1:max_k) {
  cat("Running k =", k, "\n")
  wss_33402[k] <- best_wss_k(X_33402, k, nstart = 3, iter.max = 100)
}


# =========================================================
# 5) Save results
# =========================================================
saveRDS(person_bin_33402, "person_bin_33402.rds")
saveRDS(mat_pct_33402, "mat_pct_33402.rds")
saveRDS(elbow_df_33402, "elbow_df_33402.rds")

ggsave(
  filename = "Elbow_prelog55_33402.pdf",
  plot = p_elbow_33402,
  width = 7.2,
  height = 5.0,
  units = "in",
  device = cairo_pdf
)

print(elbow_df_33402)
cat("Saved person_bin_33402.rds, mat_pct_33402.rds, elbow_df_33402.rds, and Elbow_prelog55_33402.pdf\n")

```

## Step 27: k = 3 clustering + high-resolution heatmap export for the 33,402 pre-log55 cohort

```{r}
# =========================================================
# STEP 2: k = 3 clustering + high-resolution heatmap export
# Pre-log55 cohort (N = 33,402)
# =========================================================

library(dplyr)
library(tidyr)
library(ggplot2)

stopifnot(exists("person_bin_33402"), exists("mat_pct_33402"))

# =========================================================
# 1) K-means clustering on full 96-bin timing matrix
# =========================================================
person_ids <- as.integer(as.character(rownames(mat_pct_33402)))

X <- matrix(
  as.numeric(mat_pct_33402),
  nrow = nrow(mat_pct_33402),
  ncol = ncol(mat_pct_33402)
)

set.seed(42)
k_val <- 3
kmeans_fit <- kmeans(X, centers = k_val, nstart = 10, iter.max = 100)

cat("Cluster sizes:\n")
print(table(kmeans_fit$cluster))

person_clust <- data.frame(
  person_id = person_ids,
  cluster = kmeans_fit$cluster
)

saveRDS(person_clust, "person_clusters_k3_33402.rds")
cat("Saved: person_clusters_k3_33402.rds\n")

# =========================================================
# 2) Reorder clusters into Morning / Daytime / Evening
# IMPORTANT:
# This keeps the same mapping style you used before:
#   2 -> Morning
#   1 -> Daytime
#   3 -> Evening
# If the heatmap looks mislabeled, only this mapping needs changing.
# =========================================================
person_clust$cluster_reordered <- ifelse(
  person_clust$cluster == 2, "Morning",
  ifelse(person_clust$cluster == 1, "Daytime", "Evening")
)

person_clust$cluster_reordered <- factor(
  person_clust$cluster_reordered,
  levels = c("Morning", "Daytime", "Evening")
)

cat("\nReordered cluster sizes:\n")
print(table(person_clust$cluster_reordered))

# =========================================================
# 3) Attach reordered cluster labels to person_bin
# =========================================================
person_bin_k <- person_bin_33402 %>%
  left_join(
    person_clust %>% select(person_id, cluster_reordered),
    by = "person_id"
  ) %>%
  rename(cluster_grp = cluster_reordered)

cat("\nperson_bin_k summary:\n")
cat("Rows:", nrow(person_bin_k), "\n")
cat("Missing cluster labels:", sum(is.na(person_bin_k$cluster_grp)), "\n")

# =========================================================
# 4) Order participants within cluster
# EXACT working style: cluster, then descending total sessions, then person_id
# =========================================================
order_df <- person_bin_k %>%
  group_by(person_id, cluster_grp) %>%
  summarise(total_sessions = sum(n), .groups = "drop") %>%
  arrange(cluster_grp, desc(total_sessions), person_id) %>%
  group_by(cluster_grp) %>%
  mutate(x_within = row_number()) %>%
  ungroup()

sizes <- order_df %>%
  count(cluster_grp, name = "n_clust") %>%
  arrange(cluster_grp) %>%
  mutate(offset = c(0, cumsum(n_clust)[-n()]))

order_df <- order_df %>%
  left_join(sizes %>% select(cluster_grp, offset), by = "cluster_grp") %>%
  mutate(x_idx = x_within + offset)

# =========================================================
# 5) Build plotting dataframe
# Keep exact same 30% cap
# =========================================================
plot_df <- person_bin_k %>%
  inner_join(
    order_df %>% select(person_id, cluster_grp, x_idx),
    by = c("person_id", "cluster_grp")
  ) %>%
  mutate(
    time_minutes = tod_bin * 15,
    pct_plot = pmin(pct, 30)
  ) %>%
  select(x_idx, cluster_grp, time_minutes, pct_plot)

# =========================================================
# 6) KEY FIX: complete all participant × time bins
# so missing tiles render as white instead of gray
# =========================================================
plot_df <- plot_df %>%
  complete(
    x_idx,
    time_minutes = seq(0, 1425, by = 15),
    fill = list(pct_plot = 0)
  )

bounds <- sizes %>%
  mutate(
    xmin = offset + 1,
    xmax = offset + n_clust,
    xmid = (xmin + xmax) / 2
  )

vlines <- bounds %>%
  slice(1:(n() - 1)) %>%
  pull(xmax) + 0.5

cat("\nplot_df summary:\n")
cat("Rows:", nrow(plot_df), "\n")
print(summary(plot_df$pct_plot))

# =========================================================
# 7) High-resolution heatmap
# KEY FIX: y limits widened slightly so raster tiles are not clipped
# =========================================================
fig_heatmap <- ggplot(plot_df, aes(x = x_idx, y = time_minutes, fill = pct_plot)) +
  geom_raster() +
  scale_fill_gradient(
    low = "white",
    high = "red",
    limits = c(0, 30),
    breaks = c(10, 20, 30),
    labels = function(x) paste0(x, "%"),
    name = "% of sessions",
    na.value = "white"
  ) +
  geom_vline(xintercept = vlines, linetype = "dashed", color = "grey35") +
  annotate(
    "text",
    x = bounds$xmid,
    y = 0,
    label = as.character(bounds$cluster_grp),
    vjust = -0.8,
    fontface = "bold"
  ) +
  scale_y_reverse(
    limits = c(1432.5, -7.5),
    breaks = seq(0, 1440, by = 60),
    labels = function(mins) {
      h <- (mins %/% 60) %% 24
      m <- mins %% 60
      ampm <- ifelse(h < 12, "AM", "PM")
      h12 <- h %% 12
      h12 <- ifelse(h12 == 0, 12, h12)
      sprintf("%02d:%02d %s", h12, m, ampm)
    }
  ) +
  labs(x = "Participants", y = "Time of Day") +
  coord_cartesian(clip = "off") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

fig_heatmap

# =========================================================
# 8) Export as high-resolution TIFF
# TIFF is safer than PDF for this large raster heatmap
# =========================================================
ggsave(
  filename = "Figure_Heatmap_k3_prelog55_33402.tiff",
  plot = fig_heatmap,
  width = 7.2,
  height = 5.0,
  units = "in",
  dpi = 600,
  compression = "lzw"
)

cat("High-res TIFF exported: Figure_Heatmap_k3_prelog55_33402.tiff\n")

person_clust$cluster_reordered <- ifelse(
  person_clust$cluster == 3, "Morning",
  ifelse(person_clust$cluster == 2, "Daytime", "Evening")
)

person_clust$cluster_reordered <- factor(
  person_clust$cluster_reordered,
  levels = c("Morning", "Daytime", "Evening")
)

person_bin_k <- person_bin_33402 %>%
  left_join(
    person_clust %>% select(person_id, cluster_reordered),
    by = "person_id"
  ) %>%
  rename(cluster_grp = cluster_reordered)

order_df <- person_bin_k %>%
  group_by(person_id, cluster_grp) %>%
  summarise(total_sessions = sum(n), .groups = "drop") %>%
  mutate(
    cluster_order = case_when(
      cluster_grp == "Morning" ~ 1L,
      cluster_grp == "Daytime" ~ 2L,
      cluster_grp == "Evening" ~ 3L
    )
  ) %>%
  arrange(cluster_order, desc(total_sessions), person_id) %>%
  group_by(cluster_grp, cluster_order) %>%
  mutate(x_within = row_number()) %>%
  ungroup()

sizes <- order_df %>%
  distinct(cluster_grp, cluster_order, person_id) %>%
  count(cluster_grp, cluster_order, name = "n_clust") %>%
  arrange(cluster_order) %>%
  mutate(offset = c(0, cumsum(n_clust)[-n()]))

order_df <- order_df %>%
  left_join(
    sizes %>% select(cluster_grp, cluster_order, offset),
    by = c("cluster_grp", "cluster_order")
  ) %>%
  mutate(x_idx = x_within + offset)

plot_df <- person_bin_k %>%
  inner_join(
    order_df %>% select(person_id, cluster_grp, x_idx),
    by = c("person_id", "cluster_grp")
  ) %>%
  mutate(
    time_minutes = tod_bin * 15,
    pct_plot = pmin(pct, 30)
  ) %>%
  select(x_idx, cluster_grp, time_minutes, pct_plot)

plot_df <- plot_df %>%
  complete(
    x_idx,
    time_minutes = seq(0, 1425, by = 15),
    fill = list(pct_plot = 0)
  )

bounds <- sizes %>%
  mutate(
    xmin = offset + 1,
    xmax = offset + n_clust,
    xmid = (xmin + xmax) / 2
  )

vlines <- bounds %>%
  slice(1:(n() - 1)) %>%
  pull(xmax) + 0.5

fig_heatmap <- ggplot(plot_df, aes(x = x_idx, y = time_minutes, fill = pct_plot)) +
  geom_raster() +
  scale_fill_gradient(
    low = "white",
    high = "red",
    limits = c(0, 30),
    breaks = c(10, 20, 30),
    labels = function(x) paste0(x, "%"),
    name = "% of sessions",
    na.value = "white"
  ) +
  geom_vline(xintercept = vlines, linetype = "dashed", color = "grey35") +
  annotate(
    "text",
    x = bounds$xmid,
    y = 0,
    label = as.character(bounds$cluster_grp),
    vjust = -0.8,
    fontface = "bold"
  ) +
  scale_y_reverse(
    limits = c(1432.5, -7.5),
    breaks = seq(0, 1440, by = 60),
    labels = function(mins) {
      h <- (mins %/% 60) %% 24
      m <- mins %% 60
      ampm <- ifelse(h < 12, "AM", "PM")
      h12 <- h %% 12
      h12 <- ifelse(h12 == 0, 12, h12)
      sprintf("%02d:%02d %s", h12, m, ampm)
    }
  ) +
  labs(x = "Participants", y = "Time of Day") +
  coord_cartesian(clip = "off") +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    legend.background = element_rect(fill = "white", color = NA),
    legend.key = element_rect(fill = "white", color = NA)
  )

fig_heatmap

ggsave(
  filename = "Figure_Heatmap_k3_prelog55_33402.tiff",
  plot = fig_heatmap,
  width = 7.2,
  height = 5.0,
  units = "in",
  dpi = 600,
  compression = "lzw"
)



```

## Step 28: Prevalence sensitivity analysis in 33,402
