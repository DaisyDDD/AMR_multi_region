library(tidyverse)
library(lubridate)


#Returns a dataframe of patients with positive blood cultures
df_positive_blood_culture <- function(micro_positive = micro_positive, bugnames = bugnames, 
                                      start_date = start_date, end_date = end_date){
  e_coli <- micro_positive %>%
    filter(battestname == 'BLOOD CULTURE' & grepl(tolower(paste(bugnames, collapse = "|")), tolower(bugname)))
  
  mono_microbial <- micro_positive %>%
    filter(battestname == 'BLOOD CULTURE') %>%
    group_by(pt, collectiondatetime) %>%
    summarise(bugcount = n_distinct(bugname)) %>%
    ungroup() %>% 
    filter(bugcount == 1)
  
  tmp_pt_list <- e_coli %>%
    inner_join(mono_microbial, by = c("pt", "collectiondatetime")) %>%
    arrange(pt, collectiondatetime) %>%
    group_by(pt) %>%
    mutate(
      prev_dt = lag(collectiondatetime),
      dd = if_else(pt == lag(pt), as.numeric(difftime(collectiondatetime, prev_dt, units = "days")), NA)
    ) %>%
    ungroup() %>% 
    filter(coalesce(dd, 999) > 14, collectiondatetime >= start_date, collectiondatetime <= end_date) %>%
    select(pt, collectiondatetime, accessionnumber, bugname) %>% 
    mutate(index_dt = collectiondatetime)

  return(tmp_pt_list)
}



#Returns a dataframe of antibiotic susceptibilty results for infections in the current temporary table
get_ast_result <- function(micro_amr = micro_amr, abx = abx){
  pt_index_df_ast <- tmp_pt_list %>%
    inner_join(micro_amr, by = c("pt", "collectiondatetime", "accessionnumber", "bugname")) %>%
    filter(drugname == abx, battestname == 'BLOOD CULTURE') %>%
    select(pt, index_dt, accessionnumber, bugname, drugname, drugresult) %>%
    rename(antibiotic = drugname, ast_result = drugresult) %>%
    rename_with(~ paste0("INFO_", .), c("accessionnumber", "bugname", "antibiotic")) %>%
    rename_with(~ paste0("OUTCOME_", .), c("ast_result"))
  
  return(pt_index_df_ast)
}


# Return demographics for list of inpatients as of given date
get_demographics <- function(patient_details = patient_details){
  demographics <- tmp_pt_list %>%
    inner_join(patient_details, by = "pt") %>%
    group_by(pt, index_dt) %>%
    # pick the record_date closest to index_dt (either before or after)
    slice_min(abs(as.numeric(difftime(index_dt, record_date, units = "days"))), with_ties = FALSE) %>%
    ungroup() %>%
    # adjust recorded age to index date
    mutate(
      DEMOGRAPHICS_age = age + as.numeric(difftime(index_dt, record_date, units = "days")) / 365.24
    ) %>%
    distinct(index_dt, pt, DEMOGRAPHICS_age, sex) %>% 
    rename(DEMOGRAPHICS_sex = sex)
  
  return(demographics)
}


#Get antibiotic history for each patient at each index date
get_abx_history <- function(antibiotic_courses = antibiotic_courses, antibiotic_list = antibiotic_list){

  antibiotics <- tmp_pt_list %>% 
    inner_join(antibiotic_courses, by=c("pt")) %>% 
    filter(start<index_dt & start>= index_dt - days(365)) 
  
  all=antibiotics %>% 
    group_by(pt, index_dt) %>% 
    summarise(abx_courses_any_last_365d=n()) %>% 
    ungroup() 
  
  all_time=antibiotics %>% 
    group_by(pt, index_dt) %>% 
    slice_max(start) %>% 
    ungroup() %>% 
    mutate(abx_courses_time_any_last_365d=as.numeric(difftime(index_dt,start,units = "days"))) %>% 
    distinct(pt, index_dt, abx_courses_time_any_last_365d)
  
  abx=antibiotics %>%
    filter(drug %in% antibiotic_list) %>% 
    group_by(pt, index_dt,drug) %>%
    summarise(n=n()) %>% 
    ungroup() %>% 
    mutate(drug=tolower(gsub(" |\\+|-","_",drug))) %>% 
    mutate(varname=paste0("abx_courses_",drug,"_last_365d")) %>% 
    pivot_wider(names_from = varname, values_from = n, id_cols = c("pt","index_dt")) 
  
  abx_time=antibiotics %>%
    filter(drug %in% antibiotic_list) %>% 
    group_by(pt, index_dt,drug) %>% 
    slice_max(start) %>% 
    ungroup() %>% 
    mutate(time=as.numeric(difftime(index_dt,start,units = "days"))) %>% 
    mutate(drug=tolower(gsub(" |\\+|-","_",drug))) %>% 
    mutate(varname=paste0("abx_courses_",drug,"_time_last_365d")) %>% 
    pivot_wider(names_from = varname, values_from = time, id_cols = c("pt","index_dt"))
  
  abx_history = all %>% 
    left_join(all_time, by = c("pt", "index_dt")) %>% 
    left_join(abx, by = c("pt", "index_dt")) %>% 
    left_join(abx_time, by = c("pt", "index_dt")) %>% 
    rename_with(~ paste0("ABX_", .), -c(index_dt, pt))
  
  return(abx_history)
}


#Returns a dataframe of AMR history for the current temporary table
get_amr_history <- function(micro_amr = micro_amr, antibiotic_list = antibiotic_list, 
                            bugnames = bugnames, lookback_recent_limit=2){
  amr <- tmp_pt_list %>% 
    select(pt, index_dt, index_bug=bugname) %>% 
    inner_join(micro_amr, by=c("pt")) %>% 
    filter(collectiondatetime < index_dt - days(lookback_recent_limit) & collectiondatetime >= index_dt - days(365)) 
  
  amr_abx <- amr %>%
    filter(drugname %in% antibiotic_list & drugresult %in% c("R","I")) %>% 
    group_by(pt, index_dt, drugname) %>% 
    summarise(n=n()) %>% 
    ungroup() %>% 
    mutate(drugname=tolower(gsub(" |\\+|-","_",drugname))) %>% 
    mutate(varname=paste0("amr_any_species_",drugname,"_count_last_365d")) %>% 
    pivot_wider(names_from = varname, values_from = n, id_cols = c("pt","index_dt")) 

  amr_abx_time <- amr %>% 
    filter(drugname %in% antibiotic_list & drugresult %in% c("R","I")) %>% 
    group_by(pt, index_dt, drugname) %>% 
    slice_max(collectiondatetime) %>% 
    ungroup() %>% 
    distinct(pt, index_dt, drugname, collectiondatetime) %>% 
    mutate(drugname=tolower(gsub(" |\\+|-","_",drugname))) %>% 
    mutate(time=as.numeric(difftime(index_dt,collectiondatetime,units = "days"))) %>% 
    mutate(varname=paste0("amr_any_species_",drugname,"_time_last_365d")) %>% 
    pivot_wider(names_from = varname, values_from = time, id_cols = c("pt","index_dt"))
  
  #for species analysis only
  amr_abx_actual <- amr %>% 
    filter(drugname %in% antibiotic_list & drugresult %in% c("R","I") & index_bug==bugname) %>% 
    group_by(pt, index_dt, drugname) %>% 
    summarise(n=n()) %>% 
    ungroup() %>% 
    mutate(drugname=tolower(gsub(" |\\+|-","_",drugname))) %>% 
    mutate(varname=paste0("amr_actual_species_",drugname,"_count_last_365d")) %>% 
    pivot_wider(names_from = varname, values_from = n, id_cols = c("pt","index_dt")) 
  
  amr_abx_actual_time <- amr %>% 
    filter(drugname %in% antibiotic_list & drugresult %in% c("R","I") & index_bug==bugname) %>% 
    group_by(pt, index_dt, drugname) %>% 
    slice_max(collectiondatetime) %>% 
    ungroup() %>% 
    distinct(pt, index_dt, drugname, collectiondatetime) %>% 
    mutate(drugname=tolower(gsub(" |\\+|-","_",drugname))) %>% 
    mutate(time=as.numeric(difftime(index_dt,collectiondatetime,units = "days"))) %>% 
    mutate(varname=paste0("amr_actual_species_",drugname,"_time_last_365d")) %>% 
    pivot_wider(names_from = varname, values_from = time, id_cols = c("pt","index_dt"))
  
  amr_history = amr_abx %>% 
    left_join(amr_abx_time, by = c("pt", "index_dt")) %>% 
    left_join(amr_abx_actual, by = c("pt", "index_dt")) %>% 
    left_join(amr_abx_actual_time, by = c("pt", "index_dt")) %>% 
    rename_with(~ paste0("MICRO_", .,recycle0 = TRUE), .cols = !c("index_dt", "pt") & !starts_with("amr_actual_species")) %>% 
    rename_with(~ paste0("MICRO_SPECIES_ANALYSIS_ONLY_", .,recycle0 = TRUE), starts_with("amr_actual_species")) 

  return(amr_history)
}


#Returns a dataframe of microbiology sample history for the current temporary table
get_micro_history <- function(micro_samples = micro_samples, micro_positive = micro_positive, 
                              bugnames = bugnames, lookback_recent_limit = 2){
  #count cultures sent 
  micro_sample <- tmp_pt_list %>% 
    select(pt, index_dt) %>% 
    inner_join(micro_samples, by=c("pt")) %>% 
    filter(collectiondatetime < index_dt & collectiondatetime >= index_dt - days(365)) 
  
  sample <- micro_sample %>% 
    filter(battestname %in% c('URINE CULTURE','BLOOD CULTURE')) %>% 
    group_by(pt, index_dt, battestname) %>% 
    summarise(n=n()) %>% 
    ungroup() %>% 
    mutate(varname=ifelse(battestname=='URINE CULTURE',"micro_sample_count_urine_365d",
                          "micro_sample_count_blood_365d")) %>% 
    pivot_wider(names_from = varname, values_from = n, id_cols = c("pt","index_dt")) 
  
  sample_time <- micro_sample %>% 
    filter(battestname %in% c('URINE CULTURE','BLOOD CULTURE')) %>% 
    group_by(pt, index_dt, battestname) %>% 
    slice_max(collectiondatetime) %>% 
    ungroup() %>% 
    distinct(pt, index_dt, battestname, collectiondatetime) %>% 
    mutate(time=as.numeric(difftime(index_dt,collectiondatetime,units = "days"))) %>% 
    mutate(varname=ifelse(battestname=='URINE CULTURE',"micro_sample_time_last_urine_365d",
                          "micro_sample_time_last_blood_365d")) %>% 
    pivot_wider(names_from = varname, values_from = time, id_cols = c("pt","index_dt"))
  
  #count positive cultures 
  micro <- tmp_pt_list %>% 
    select(pt, index_dt) %>% 
    inner_join(micro_positive, by=c("pt")) %>% 
    filter(collectiondatetime < index_dt - days(lookback_recent_limit) & collectiondatetime >= index_dt - days(365)) 
  
  positive <- micro %>% 
    filter(battestname %in% c('URINE CULTURE','BLOOD CULTURE')) %>% 
    group_by(pt, index_dt, battestname) %>% 
    summarise(n=n()) %>% 
    ungroup() %>% 
    mutate(varname=ifelse(battestname=='URINE CULTURE',"micro_positive_any_species_count_urine_365d",
                          "micro_positive_any_species_count_blood_365d")) %>% 
    pivot_wider(names_from = varname, values_from = n, id_cols = c("pt","index_dt")) 
  
  positive_time <- micro %>% 
    filter(battestname %in% c('URINE CULTURE','BLOOD CULTURE')) %>% 
    group_by(pt, index_dt, battestname) %>% 
    slice_max(collectiondatetime) %>% 
    ungroup() %>% 
    distinct(pt, index_dt, battestname, collectiondatetime) %>% 
    mutate(time=as.numeric(difftime(index_dt,collectiondatetime,units = "days"))) %>% 
    mutate(varname=ifelse(battestname=='URINE CULTURE',"micro_positive_time_last_urine_365d",
                          "micro_positive_time_last_blood_365d")) %>% 
    pivot_wider(names_from = varname, values_from = time, id_cols = c("pt","index_dt"))
  
  positive_specific <- micro %>% 
    filter(battestname %in% c('URINE CULTURE','BLOOD CULTURE') & grepl(tolower(paste(bugnames, collapse = "|")), tolower(bugname))) %>% 
    group_by(pt, index_dt, battestname) %>% 
    summarise(n=n()) %>% 
    ungroup() %>% 
    mutate(varname=ifelse(battestname=='URINE CULTURE',"micro_positive_specific_species_count_urine_365d",
                          "micro_positive_specific_species_count_blood_365d")) %>% 
    pivot_wider(names_from = varname, values_from = n, id_cols = c("pt","index_dt")) 
  
  positive_time_specific <- micro %>% 
    filter(battestname %in% c('URINE CULTURE','BLOOD CULTURE') & grepl(tolower(paste(bugnames, collapse = "|")), tolower(bugname))) %>% 
    group_by(pt, index_dt, battestname) %>% 
    slice_max(collectiondatetime) %>% 
    ungroup() %>% 
    distinct(pt, index_dt, battestname, collectiondatetime) %>% 
    mutate(time=as.numeric(difftime(index_dt,collectiondatetime,units = "days"))) %>% 
    mutate(varname=ifelse(battestname=='URINE CULTURE',"micro_positive_specific_species_time_last_urine_365d",
                          "micro_positive_specific_species_time_last_blood_365d")) %>% 
    pivot_wider(names_from = varname, values_from = time, id_cols = c("pt","index_dt"))
  
  micro_history <- sample %>% 
    left_join(sample_time, by = c("pt", "index_dt")) %>% 
    left_join(positive, by = c("pt", "index_dt")) %>% 
    left_join(positive_time,  by = c("pt", "index_dt")) %>% 
    left_join(positive_specific, by = c("pt", "index_dt")) %>% 
    left_join(positive_time_specific, by = c("pt", "index_dt")) %>% 
    rename_with(~ paste0("MICRO_", .,recycle0 = TRUE), -c(index_dt, pt))
  
  return(micro_history)
}




  