#Check MCAR assumption for all metabolite measures with Total Anxiety Score
#321 of the 2395 metabolite violate MCAR assumption. Need to run under MAR
library(dplyr)
library(tidyr)
data_long <- read.csv('raw_analysis_data.csv')

metabolite_measures <- unique(data_long$Sample) #2395

MCAR_check_failed_metabolites <- c()

for(i in 1:length(metabolite_measures)){
  print(i)
  data_used <- data_long[data_long$Sample == metabolite_measures[i],]
  data_covariates <- data_used %>% select(SID, timepoint, CurrentlySmoking, CurrentETOH, Race, BMI, Value, TotalAnxietyScore)
  
  time_invariant <- data_covariates %>%
    select(SID, CurrentlySmoking, CurrentETOH, Race, BMI) %>%
    distinct()  
  
  time_varying <- data_covariates %>%
    select(SID, timepoint, Value, TotalAnxietyScore) %>%
    pivot_wider(
      id_cols = SID,
      names_from = timepoint,
      values_from = c(Value, TotalAnxietyScore),
      names_sep = "_t"
    )
  
  #join the covariates with time-varying measures as wide data
  wide_data <- time_invariant %>%
    left_join(time_varying, by = "SID")
  
  
  #################
  #CHECK MCAR FOR METABOLITE MEASURE
  #################
  
  wide_data$missing_Value_t2 <- is.na(wide_data$Value_t2) * 1
  wide_data$missing_Value_t3 <- is.na(wide_data$Value_t3) * 1  
  wide_data$missing_Value_t4 <- is.na(wide_data$Value_t4) * 1
  
  #check missingness at t2
  t2_check <- glm(missing_Value_t2 ~ Value_t1 + TotalAnxietyScore_t1, 
                  data = na.omit(wide_data %>% select(missing_Value_t2, Value_t1, TotalAnxietyScore_t1, 
                                                      BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
  t2_metabolites_check <- summary(t2_check)$coef
  
  if(any(t2_metabolites_check[c(2:3),4] < 0.05)){
    t2_check_null <- glm(missing_Value_t2 ~ 1, 
                         data = na.omit(wide_data %>% select(missing_Value_t2, Value_t1, TotalAnxietyScore_t1, 
                                                             BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
    test <- anova(t2_check, t2_check_null, test = 'Chisq')
    if(test$`Pr(>Chi)`[2] < 0.05){
      print(test)
      MCAR_check_failed_metabolites <- c(MCAR_check_failed_metabolites, metabolite_measures[i])
      cat(metabolite_measures[i], ' violates MCAR in metabolite measure at t2, added to list \n')
      next
    }
  }
  
  #check missingness at t3
  t3_check <- glm(missing_Value_t3 ~ Value_t2 + 
                    TotalAnxietyScore_t2,
                  data = na.omit(wide_data %>% select(missing_Value_t3, Value_t2, TotalAnxietyScore_t2, 
                                                      BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
  t3_metabolites_check <- summary(t3_check)$coef
  
  if(any(t3_metabolites_check[c(2:3),4] < 0.05)){
    t3_check_null <- glm(missing_Value_t3 ~ 1, 
                         data = na.omit(wide_data %>% select(missing_Value_t3, Value_t2, TotalAnxietyScore_t2, 
                                                             BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
    test <- anova(t3_check, t3_check_null, test = 'Chisq')
    if(!is.na(test$`Pr(>Chi)`[2])){
      if(test$`Pr(>Chi)`[2] < 0.05){
        print(test)
        MCAR_check_failed_metabolites <- c(MCAR_check_failed_metabolites, metabolite_measures[i])
        cat(metabolite_measures[i], ' violates MCAR in metabolite measure at t3, added to list \n')
        next
      }
    }
  }
  
  #check missingness at t4
  t4_check <- glm(missing_Value_t4 ~ Value_t3 +
                    TotalAnxietyScore_t3,
                  data = na.omit(wide_data %>% select(missing_Value_t4, Value_t3, TotalAnxietyScore_t3, 
                                                      BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
  t4_metabolites_check <- summary(t4_check)$coef
  
  if(any(t4_metabolites_check[c(2:3),4] < 0.05)){
    t4_check_null <- glm(missing_Value_t4 ~ 1, 
                         data = na.omit(wide_data %>% select(missing_Value_t4, Value_t3, TotalAnxietyScore_t3, 
                                                             BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
    test <- anova(t4_check, t4_check_null, test = 'Chisq')
    if(test$`Pr(>Chi)`[2] < 0.05){
      print(test)
      MCAR_check_failed_metabolites <- c(MCAR_check_failed_metabolites, metabolite_measures[i])
      cat(metabolite_measures[i], ' violates MCAR in metabolite measure at t4, added to list \n')
      next
    }
  }
  
  
  #################
  #CHECK MCAR FOR ANXIETY MEASURE
  #################
  # Missing indicators for TotalAnxietyScore
  wide_data$missing_Anxiety_t2 <- is.na(wide_data$TotalAnxietyScore_t2) * 1
  wide_data$missing_Anxiety_t3 <- is.na(wide_data$TotalAnxietyScore_t3) * 1
  wide_data$missing_Anxiety_t4 <- is.na(wide_data$TotalAnxietyScore_t4) * 1
  
  #check missingness at t2
  t2_anxiety_check <- glm(missing_Anxiety_t2 ~ Value_t1 + TotalAnxietyScore_t1, 
                          data = na.omit(wide_data %>% select(missing_Anxiety_t2, Value_t1, TotalAnxietyScore_t1, 
                                                              BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
  t2_Anxiety_check <- summary(t2_anxiety_check)$coef
  
  if(any(t2_Anxiety_check[c(2:3),4] < 0.05)){
    t2_anxiety_check_null <- glm(missing_Anxiety_t2 ~ 1, 
                         data = na.omit(wide_data %>% select(missing_Anxiety_t2, Value_t1, TotalAnxietyScore_t1, 
                                                             BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
    test <- anova(t2_anxiety_check, t2_anxiety_check_null, test = 'Chisq')
    if(test$`Pr(>Chi)`[2] < 0.05){
      print(test)
      MCAR_check_failed_metabolites <- c(MCAR_check_failed_metabolites, metabolite_measures[i])
      cat(metabolite_measures[i], ' violates MCAR in anxiety score at t2, added to list \n')
      next
    }
  }
  
  #check missingness at t3
  t3_anxiety_check <- glm(missing_Anxiety_t3 ~ Value_t2 + 
                            TotalAnxietyScore_t2,
                          data = na.omit(wide_data %>% select(missing_Anxiety_t3, Value_t2, TotalAnxietyScore_t2, 
                                                              BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
  t3_Anxiety_check <- summary(t3_anxiety_check)$coef
  
  if(any(t3_Anxiety_check[c(2:3),4] < 0.05)){
    t3_anxiety_check_null <- glm(missing_Anxiety_t3 ~ 1, 
                                 data = na.omit(wide_data %>% select(missing_Anxiety_t3, Value_t2, TotalAnxietyScore_t2, 
                                                                     BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
    test <- anova(t3_anxiety_check, t3_anxiety_check_null, test = 'Chisq')
    if(!is.na(test$`Pr(>Chi)`[2])){
      if(test$`Pr(>Chi)`[2] < 0.05){
        print(test)
        MCAR_check_failed_metabolites <- c(MCAR_check_failed_metabolites, metabolite_measures[i])
        cat(metabolite_measures[i], ' violates MCAR in anxiety score at t3, added to list \n')
        next
      }
    }
    
  }
  
  #check missingness at t4
  t4_anxiety_check <- glm(missing_Anxiety_t4 ~ Value_t3 +
                            TotalAnxietyScore_t3,
                          data = na.omit(wide_data %>% select(missing_Anxiety_t4, Value_t3, TotalAnxietyScore_t3, 
                                                              BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
  t4_Anxiety_check <- summary(t4_anxiety_check)$coef
  
  if(any(t4_Anxiety_check[c(2:3),4] < 0.05)){
    t4_anxiety_check_null <- glm(missing_Anxiety_t4 ~ 1, 
                                 data = na.omit(wide_data %>% select(missing_Anxiety_t4, Value_t3, TotalAnxietyScore_t3, 
                                                                     BMI, CurrentlySmoking, CurrentETOH, Race)), family = binomial())
    test <- anova(t4_anxiety_check, t4_anxiety_check_null, test = 'Chisq')
    if(test$`Pr(>Chi)`[2] < 0.05){
      print(test)
      MCAR_check_failed_metabolites <- c(MCAR_check_failed_metabolites, metabolite_measures[i])
      cat(metabolite_measures[i], ' violates MCAR in anxiety score at t4, added to list \n')
      next
    }
  }
}


save(MCAR_check_failed_metabolites, file = 'Anxiety_MCAR_check_failed_metabolites.RData')
