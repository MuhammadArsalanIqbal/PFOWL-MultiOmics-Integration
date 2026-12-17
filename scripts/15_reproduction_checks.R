# Reproduction audit: structural output and input checks.
check_log <- list()
record <- function(item,passed,detail="") {
  check_log[[length(check_log)+1L]] <<- data.frame(Check=item,Pass=isTRUE(passed),Detail=as.character(detail))
}
record("Control-excluded input",nrow(data_list$miRNA)==90L && !any(removed_controls %in% rownames(data_list$miRNA)),"90 biological targets")
record("Five freshly trained models",length(trained_models)==5L)
record("Seven main figure PDFs",all(file.exists(file.path(main_fig,paste0("Figure_",1:7,".pdf")))))
record("Six individual plus combined supplementary workbooks",all(file.exists(file.path(journal_tab,c(vapply(table_specs,`[[`,character(1),"file"),"Supplementary Table S1-S6.xlsx")))))
checks <- bind_rows(check_log)
utils::write.csv(checks,file.path(main_dir,"02_Main_Tables","Reproduction_Checks.csv"),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(table_dir,"SessionInfo_end.txt"))
print(checks)
status <- if(all(checks$Pass)) "COMPLETED: structural checks passed; numerical results require scientific review." else "REVIEW: one or more structural checks failed. Inspect Reproduction_Checks.csv."
writeLines(c(status,"The original qPCR reference stability and chip/batch audit remain outstanding."),file.path(main_dir,"REPRODUCTION_STATUS.txt"))
if(!all(checks$Pass)) warning(status)
