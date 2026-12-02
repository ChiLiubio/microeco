#' @title 
#' Create \code{trans_env} object to analyze the association between environmental factor and microbial community.
#'
#' @description
#' This class is a wrapper for a series of operations associated with environmental measurements, including redundancy analysis, 
#' variation partitioning analysis, mantel test, correlation analysis and linear fitting.
#'
#' @export
trans_env <- R6Class(classname = "trans_env",
	public = list(
		#' @param dataset the object of \code{\link{microtable}} Class.
		#' @param env_cols default NULL; either numeric vector or character vector to select columns in \code{microtable$sample_table}, i.e. dataset$sample_table. 
		#'    This parameter should be used in the case that all the required environmental data is in \code{sample_table} of your \code{microtable} object.
		#'    Otherwise, please use \code{add_data} parameter.
		#' @param add_data default NULL; \code{data.frame} format; provide the environmental data in the format \code{data.frame}; rownames should be sample names.
		#'   This parameter should be used when the \code{microtable$sample_table} object does not have environmental data. 
		#'   Under this circumstance, the \code{env_cols} parameter can not be used because no data can be selected.
		#' @param character2numeric default FALSE; whether convert all the character or factor columns to numeric type using the \code{dropallfactors} function.
		#'   If TRUE, character columns will first be attempted to convert to numeric. If that fails, they will be converted to the factor type and then to numeric.
		#' @param standardize default FALSE; whether scale environmental variables to zero mean and unit variance.
		#' @param complete_na default FALSE; Whether fill the NA (missing value) in the environmental data;
		#'   If TRUE, the function can run the interpolation with the \code{mice} package.
		#' @return \code{data_env} stored in the object.
		#' @examples
		#' \donttest{
		#' data(dataset)
		#' data(env_data_16S)
		#' t1 <- trans_env$new(dataset = dataset, add_data = env_data_16S[, 4:11])
		#' }
		initialize = function(
			dataset = NULL, 
			env_cols = NULL, 
			add_data = NULL, 
			character2numeric = FALSE, 
			standardize = FALSE, 
			complete_na = FALSE
			){
			if(is.null(dataset)){
				message("The dataset not provided. Remember to provide additional data in the correponding function ...")
			}
			if(is.null(add_data)){
				if(!is.null(env_cols)){
					if(is.null(dataset)){
						stop("The env_cols parameter can not be used when dataset is NULL! Please provide dataset when creating the object, or use the add_data parameter instead !")
					}
					env_data <- dataset$sample_table[, env_cols, drop = FALSE]
				}else{
					env_data <- NULL
					message("Both env_cols and add_data are NULL. Remember to provide additional data in the correponding function ...")
				}
			}else{
				if(is.null(dataset)){
					env_data <- add_data
				}else{
					if(!any(rownames(add_data) %in% rownames(dataset$sample_table))){
						stop("No valid rowname in add_data! Rownames must be sample names in the input add_data!")
					}
					env_data <- add_data[rownames(add_data) %in% rownames(dataset$sample_table), , drop = FALSE]
				}
			}
			if(!is.null(dataset)){
				use_dataset <- clone(dataset)
				if(!is.null(env_data)){
					inter_sum <- sum(rownames(use_dataset$sample_table) %in% rownames(env_data))
					if(inter_sum < nrow(use_dataset$sample_table)){
						message(nrow(use_dataset$sample_table) - inter_sum, " sample(s) not found in environmental data ...")
						filter_names <- use_dataset$sample_table %>% rownames %>% .[!. %in% rownames(env_data)]
						message("Filter sample(s): ", paste(filter_names, collapse = " "), " ...")
						use_dataset$sample_table %<>% base::subset(rownames(.) %in% rownames(env_data))
						use_dataset$tidy_dataset(main_data = FALSE)
						message("The pruned microtable is stored in object$dataset ...")
					}
					env_data %<>% .[rownames(use_dataset$sample_table), , drop = FALSE]
				}
				self$dataset <- use_dataset
			}else{
				self$dataset <- NULL
			}
			if(!is.null(env_data)){
				if(complete_na){
					env_data[env_data == ""] <- NA
					env_data %<>% dropallfactors(., unfac2num = TRUE)
					env_data[] <- lapply(env_data, function(x){if(is.character(x)) as.factor(x) else x})
					env_data %<>% mice::mice(print = FALSE) %>% mice::complete(., 1)
				}
				if(character2numeric){
					env_data %<>% dropallfactors(., unfac2num = TRUE, char2num = TRUE)
				}
				if(standardize){
					# decostand only accepts numeric data, so give a readable message instead of the internal error
					check_cols <- !vapply(env_data, is.numeric, logical(1))
					if(any(check_cols)){
						stop("The standardize parameter requires all the columns in the environmental data to be numeric; non-numeric column(s): ", 
							paste0(colnames(env_data)[check_cols], collapse = " "), 
							". Please use the character2numeric parameter or provide numeric data when creating the object !")
					}
					env_data %<>% decostand(., method = "standardize", MARGIN = 2)
				}
			}
			self$data_env <- env_data
			if(!is.null(env_data)){
				message("Env data is stored in object$data_env ...")
			}
		},
		#' @description
		#' Differential test of environmental variables across groups.
		#'
		#' @param group default NULL; a colname of \code{sample_table} used to compare values across groups.
		#' @param by_group default NULL; perform differential test among groups (\code{group} parameter) within each group (\code{by_group} parameter).
		#' @param method default "KW"; see the following available options:
		#'   \describe{
		#'     \item{\strong{'KW'}}{KW: Kruskal-Wallis Rank Sum Test for all groups (>= 2)}
		#'     \item{\strong{'KW_dunn'}}{Dunn's Kruskal-Wallis Multiple Comparisons, see \code{dunnTest} function in \code{FSA} package}
		#'     \item{\strong{'wilcox'}}{Wilcoxon Rank Sum and Signed Rank Tests for all paired groups}
		#'     \item{\strong{'t.test'}}{Student's t-Test for all paired groups}
		#'     \item{\strong{'anova'}}{Duncan's new multiple range test for one-way anova; see \code{duncan.test} function of \code{agricolae} package.
		#'     	  For multi-factor anova, see \code{aov}}
		#'     \item{\strong{'scheirerRayHare'}}{Scheirer Ray Hare test for nonparametric test used for a two-way factorial experiment; 
		#'     	  see \code{scheirerRayHare} function of \code{rcompanion} package}
		#'     \item{\strong{'lm'}}{Linear model based on the \code{lm} function}
		#'     \item{\strong{'lme'}}{lme: Linear Mixed Effect Model based on the \code{lmerTest} package. 
		#'     	  The \code{formula} parameter should be provided.}
		#'     \item{\strong{'glmm'}}{Generalized linear mixed model (GLMM) based on the glmmTMB package. 
		#'     	  The \code{formula} and \code{family} parameters are needed. 
		#'     	  Please refer to glmmTMB package to select the family function, e.g. \code{family = glmmTMB::lognormal(link = "log")}.
		#'     	  The usage of formula is similar with that in 'lme' method.
		#'     	  For the details of return table, please refer to the help document of trans_diff class.}
		#'   }
		#' @param ... parameters passed to \code{cal_diff} function of \code{\link{trans_alpha}} class.
		#' @return \code{res_diff} stored in the object.
		#'   In the data frame, 'Group' column means that the group has the maximum median or mean value across the test groups;
		#'   For non-parametric methods, median value; For t.test, mean value.
		#' @examples
		#' \donttest{
		#' t1$cal_diff(group = "Group", method = "KW")
		#' t1$cal_diff(group = "Group", method = "anova")
		#' }
		cal_diff = function(group = NULL, by_group = NULL, method = c("KW", "KW_dunn", "wilcox", "t.test", "anova", "scheirerRayHare", "lm", "lme", "glmm")[1], ...){
			if(is.null(group) & ! method %in% c("anova", "scheirerRayHare", "lm", "lme", "glmm")){
				stop("The group parameter is necessary for the method: ", method, "!")
			}
			if(!is.null(group)){
				if(!group %in% colnames(self$dataset$sample_table)){
					stop("Provided parameter group must be one colname of sample_table! Please check it!")
				}
			}
			if(is.null(self$data_env)){
				stop("The data_env is NULL! Please check the data input when creating the object !")
			}else{
				env_data <- self$data_env
				env_data <- private$check_numeric(env_data)
			}
			tem_data <- clone(self$dataset)
			
			tem_data$alpha_diversity <- env_data
			tmp_alpha <- suppressMessages(trans_alpha$new(dataset = tem_data, group = group, by_group = by_group))
			suppressMessages(tmp_alpha$cal_diff(method = method, ...))
			self$res_diff <- tmp_alpha$res_diff
			self$res_diff_tmp <- tmp_alpha
			self$group <- group
			message('The result is stored in object$res_diff ...')
			invisible(self)
		},
		#' @description
		#' Plot environmental variables across groups and add the significance label.
		#'
		#' @param ... parameters passed to \code{plot_alpha} in \code{\link{trans_alpha}} class. 
		#' 	 Please see \code{plot_alpha} function of \code{\link{trans_alpha}} for all the available parameters.
		plot_diff = function(...){
			if(is.null(self$res_diff_tmp)){
				stop("Please first run cal_diff function!")
			}
			res_diff_tmp <- self$res_diff_tmp
			res_diff_tmp$res_diff <- self$res_diff
			plot_args <- list(...)
			# the measure parameter in plot_alpha defaults to an alpha diversity index (e.g. "Shannon"),
			# however, it represents the environmental variable name in the trans_env class;
			# so it must be overwritten explicitly here, otherwise the default value will fail the internal check
			if(is.null(plot_args$measure)){
				plot_args$measure <- as.character(unique(self$res_diff$Measure))[1]
				message("No measure parameter provided; use the first environmental variable: ", plot_args$measure, " ...")
			}else{
				if(! all(plot_args$measure %in% self$res_diff$Measure)){
					stop("Please provide correct measure name(s) from: ", paste0(unique(self$res_diff$Measure), collapse = "; "), " !")
				}
			}
			do.call(res_diff_tmp$plot_alpha, plot_args)
		},
		#' @description
		#' Calculate the autocorrelations among environmental variables.
		#'
		#' @param group default NULL; a colname of sample_table; used to perform calculations for different groups.
		#' @param ggpairs default TRUE; whether use \code{GGally::ggpairs} function to plot the correlation results.
		#' 	  If \code{ggpairs = FALSE}, the function will output a table with all the values instead of a graph.
		#' 	  In this case, the function will call \code{cal_cor} to calculate autocorrelation instead of using the ggpairs function in GGally, 
		#' 	  so please use parameter passing to control more options.
		#' @param color_values default \code{RColorBrewer::brewer.pal}(8, "Dark2"); colors palette.
		#' @param alpha default 0.8; the alpha value to add transparency in colors; useful when group is not NULL.
		#' @param ... parameters passed to \code{GGally::ggpairs} when \code{ggpairs = TRUE} or 
		#' 	  passed to \code{cal_cor} of \code{trans_env} class when \code{ggpairs = FALSE}.
		#' @return \code{ggmatrix} when \code{ggpairs = TRUE} or data.frame object when \code{ggpairs = FALSE}.
		#' @examples
		#' \dontrun{
		#' # Spearman correlation
		#' t1$cal_autocor(upper = list(continuous = GGally::wrap("cor", method= "spearman")))
		#' }
		cal_autocor = function(group = NULL, ggpairs = TRUE, color_values = RColorBrewer::brewer.pal(8, "Dark2"), alpha = 0.8, ...){
			if(!requireNamespace("GGally", quietly = TRUE)){
				stop("Please first install GGally with the command: install.packages('GGally') !")
			}
			if(is.null(self$data_env)){
				stop("The data_env is NULL! Please check the data input when creating the object !")
			}else{
				env_data <- private$check_numeric(self$data_env)
			}
			if(ggpairs){
				if(is.null(group)){
					g <- GGally::ggpairs(env_data, ...)
				}else{
					sample_table <- self$dataset$sample_table
					if(! group %in% colnames(sample_table)){
						stop("Please provide a correct group name!")
					}
					merge_data <- cbind.data.frame(sample_table[, group, drop = FALSE], env_data[rownames(sample_table), , drop = FALSE])
					g <- GGally::ggpairs(merge_data, aes_meco(colour = group, alpha = alpha),  ...)
					# Loop through each plot changing relevant scales 
					for(i in 1:g$nrow){
						for(j in 1:g$ncol){
							g[i, j] <- g[i, j] + 
								scale_fill_manual(values = color_values) +
								scale_color_manual(values = color_values)
						}
					}
				}
				g
			}else{
				tmp <- suppressMessages(trans_env$new(dataset = self$dataset, add_data = env_data))
				suppressMessages(tmp$cal_cor(add_abund_table = env_data, by_group = group, ...))
				res <- tmp$res_cor
				colnames(res)[1:3] <- c("group", "Env1", "Env2")
				res
			}
		},
		#' @description
		#' Constrained ordination analysis.
		#'
		#' @param method default c("RDA", "dbRDA", "CCA")[1]; the ordination method; 
		#'   "RDA": redundancy analysis, "dbRDA": distance-based RDA, "CCA": correspondence analysis.
		#' @param feature_sel default FALSE; whether perform the feature selection based on forward selection method.
		#' @param taxa_level default NULL; the taxonomic level used in RDA or CCA.
		#'   Default NULL means using the merged data at "Genus" level. "ASV" or "OTU" can also be provided for the use of \code{otu_table} in microtable object.
		#' @param taxa_filter_thres default NULL; relative abundance threshold used to filter taxa when method is "RDA" or "CCA".
		#' @param use_measure default NULL; a name of beta diversity matrix; only available when parameter \code{method = "dbRDA"};
		#' 	 If not provided, use the first beta diversity matrix in the \code{microtable$beta_diversity} automatically.
		#' @param add_matrix default NULL; additional distance matrix provided, when the user does not want to use the beta diversity matrix within the dataset;
		#'   only available when method = "dbRDA".
		#' @param ... paremeters passed to \code{rda}, \code{dbrda} or \code{cca} function of \code{vegan} package according to the \code{method} parameter.
		#' @return \code{res_ordination} and \code{res_ordination_R2} stored in the object.
		#' @examples
		#' \donttest{
		#' t1$cal_ordination(method = "dbRDA", use_measure = "bray")
		#' t1$cal_ordination(method = "RDA", taxa_level = "Genus")
		#' t1$cal_ordination(method = "CCA", taxa_level = "Genus")
		#' }
		cal_ordination = function(
			method = c("RDA", "dbRDA", "CCA")[1],
			feature_sel = FALSE,
			taxa_level = NULL,
			taxa_filter_thres = NULL,
			use_measure = NULL,
			add_matrix = NULL,
			...
			){
			if(length(method) > 1){
				stop("The method parameter should have only one option!")
			}
			if(! method %in% c("RDA", "dbRDA", "CCA")){
				stop("The method should be one of 'RDA', 'dbRDA' and 'CCA' !")
			}
			if(is.null(self$data_env)){
				stop("The data_env is NULL! Please check the data input when creating the object !")
			}else{
				env_data <- self$data_env
			}
			
			if(method == "dbRDA"){
				# add_matrix has the priority
				if(!is.null(add_matrix)){
					use_matrix <- add_matrix
					message("Use the additional matrix provided for dbRDA ...")
				}else{
					if(is.null(self$dataset)){
						stop("No dataset is found in the object! please check the input!")
					}else{
						if(is.null(self$dataset$beta_diversity)){
							message("The beta_diversity in dataset is NULL; try to calculate it ...")
							self$dataset$cal_betadiv(unifrac = FALSE)
							message("Calculating done ...")
						}
						if(!is.null(use_measure)){
							if(! use_measure %in% names(self$dataset$beta_diversity)){
								stop("Please make sure use_measure: ", use_measure, " is in the dataset$beta_diversity!")
							}else{
								use_matrix <- self$dataset$beta_diversity[[use_measure]]
								message("Use ", use_measure, " in dataset$beta_diversity for dbRDA ...")
							}
						}else{
							use_matrix <- self$dataset$beta_diversity[[1]]
							message("Parameter use_measure not provided; use the first matrix in dataset$beta_diversity ...")
						}
					}
				}
				use_data <- use_matrix[rownames(env_data), rownames(env_data)] %>% as.dist
			}
			if(method %in% c("RDA", "CCA")){
				if(is.null(self$dataset)){
					stop("The dataset in the object is NULL! Please provide dataset when creating the object!")
				}
				if(is.null(taxa_level)){
					if("Genus" %in% colnames(self$dataset$tax_table)){
						taxa_level <- "Genus"
						message("No taxa_level provided; use Genus level automatically !")
					}else{
						taxa_level <- "OTU"
						message("No taxa_level provided; use otu_table as the feature abundance input!")
					}
				}
				if(taxa_level == "OTU"){
					use_abund <- self$dataset$otu_table
					cat("The taxa_level is OTU; Use otu_table as abundance table input ...\n")
					# add OTU as one column to make the operations concordant
					if(! taxa_level %in% colnames(self$dataset$tax_table)){
						if("add_rownames2tax" %in% names(self$dataset)){
							self$dataset$add_rownames2tax(use_name = taxa_level)
						}else{
							self$dataset$add_rownames2taxonomy(use_name = taxa_level)
						}
					}
				}else{
					check_tax_level(taxa_level, self$dataset)
					newdat <- self$dataset$merge_taxa(taxa_level)
					use_abund <- newdat$otu_table
				}
				if(!is.null(taxa_filter_thres)){
					use_abund <- use_abund[rowSums(use_abund)/sum(use_abund) > taxa_filter_thres, , drop = FALSE]
				}
				use_data <- as.data.frame(t(use_abund))
			}
			if(feature_sel == TRUE){
				message('Start forward selection ...')
				if(method == "dbRDA"){
					mod0 <- dbrda(use_data ~ 1, env_data, ...)
					mod1 <- dbrda(use_data ~ ., env_data, ...)
				}
				if(method == "RDA"){
					mod0 <- rda(use_data ~ 1, env_data, ...)
					mod1 <- rda(use_data ~ ., env_data, ...)					
				}
				if(method == "CCA"){
					mod0 <- cca(use_data ~ 1, env_data, ...)
					mod1 <- cca(use_data ~ ., env_data, ...)					
				}
				
				mod0$call$data <- env_data
				forward_res <- vegan::ordiR2step(mod0, scope = formula(mod1), direction="forward", perm.max = 999)
				forward_res$call$data <- quote(env_data)
				
				res_sign <- gsub("+ ", "", rownames(data.frame(forward_res$anova)), fixed = TRUE)
				if(length(res_sign) == 0){
					stop("Non variables obtained after selection according to model. Check method and data!")
				}
				res_sign <- res_sign[1:(length(res_sign) - 1)]
				if(length(res_sign) == 0){
					stop("No variable retained after the forward selection! Please check the input data and the method parameter!")
				}
				if(! all(res_sign %in% colnames(env_data))){
					res_sign %<>% gsub("^`|`$", "", .)
					if(! all(res_sign %in% colnames(env_data))){
						warning("One or more selected variables (", paste0(res_sign[! res_sign %in% colnames(env_data)], collapse = "; "), 
							") do not match the original variable names! Please report this to the maintainer!")
					}
				}
				message("Selected variables: ", paste0(res_sign, collapse = "; "))
				env_data <- env_data[, res_sign, drop = FALSE]
			}
			self$ordination_method <- method
			self$taxa_level <- taxa_level
			if(method == "dbRDA"){
				res_ordination <- dbrda(use_data ~ ., env_data, ...)
			}
			if(method == "RDA"){
				res_ordination <- rda(use_data ~ ., env_data, ...)
			}
			if(method == "CCA"){
				res_ordination <- cca(use_data ~ ., env_data, ...)
			}
			self$res_ordination <- res_ordination
			message('The original ordination result is stored in object$res_ordination ...')
			self$res_ordination_R2 <- unlist(RsquareAdj(res_ordination))
			message('The R2 is stored in object$res_ordination_R2 ...')
			invisible(self)
		},
		#' @description
		#' Use anova to test the significance of the terms and axis in ordination.
		#'
		#' @param ... parameters passed to \code{anova} function.
		#' @return \code{res_ordination_terms and res_ordination_axis} stored in the object.
		#' @examples
		#' \donttest{
		#' t1$cal_ordination_anova()
		#' }
		cal_ordination_anova = function(...){
			if(is.null(self$res_ordination)){
				stop("Please first run cal_ordination function to obtain the ordination result!")
			}else{
				# Note: the 'permu' and 'perm.max' parameters used in the old versions are removed here, 
				# because they are silently absorbed by the '...' of vegan::anova.cca and never take effect.
				# The parameter 'permutations' in vegan::anova.cca is located after '...', so it can not be 
				# matched by the partial matching of R; please pass it explicitly if a specific number is needed, 
				# e.g., cal_ordination_anova(permutations = 1000). Otherwise the vegan default is used.
				self$res_ordination_terms <- anova(self$res_ordination, by = "terms", ...)
				message('The terms anova result is stored in object$res_ordination_terms ...')
				self$res_ordination_axis <- anova(self$res_ordination, by = "axis", ...)
				message('The axis anova result is stored in object$res_ordination_axis ...')
			}
			invisible(self)
		},
		#' @description
		#' Fit each environmental vector onto the ordination to obtain the contribution of each variable.
		#'
		#' @param ... the parameters passed to \code{vegan::envfit} function.
		#' @return \code{res_ordination_envfit} stored in the object.
		#' @examples
		#' \donttest{
		#' t1$cal_ordination_envfit()
		#' }
		cal_ordination_envfit = function(...){
			if(is.null(self$res_ordination)){
				stop("Please first run cal_ordination function to obtain the ordination result!")
			}else{
				self$res_ordination_envfit <- vegan::envfit(self$res_ordination, self$data_env, ...)
				message('Result is stored in object$res_ordination_envfit ...')
			}
			invisible(self)
		},
		#' @description
		#' Transform ordination results for the following plot.
		#'
		#' @param show_taxa default 10; taxa number shown in the plot.
		#' @param adjust_arrow_length default FALSE; whether adjust the arrow length to be clearer.
		#' @param min_perc_env default 0.1; used for scaling up the minimum of env arrow; multiply by the maximum distance between samples and origin.
		#' @param max_perc_env default 0.8; used for scaling up the maximum of env arrow; multiply by the maximum distance between samples and origin.
		#' @param min_perc_tax default 0.1; used for scaling up the minimum of tax arrow; multiply by the maximum distance between samples and origin.
		#' @param max_perc_tax default 0.8; used for scaling up the maximum of tax arrow; multiply by the maximum distance between samples and origin.
		#' @return \code{res_ordination_trans} stored in the object.
		#' @examples
		#' \donttest{
		#' t1$trans_ordination(adjust_arrow_length = TRUE, min_perc_env = 0.1, max_perc_env = 1)
		#' }
		trans_ordination = function(
			show_taxa = 10, 
			adjust_arrow_length = FALSE, 
			min_perc_env = 0.1, 
			max_perc_env = 0.8, 
			min_perc_tax = 0.1, 
			max_perc_tax = 0.8
			){
			if(is.null(self$res_ordination)){
				message("The res_ordination is not found! Call the cal_ordination function automatically with default settings ... ")
				self$cal_ordination()
			}
			res_ordination <- self$res_ordination
			scrs <- scores(res_ordination)
			scrs$biplot <- scores(res_ordination, choices = c(1, 2), "bp", scaling = "sites")
			df_sites <- cbind.data.frame(scrs$sites, self$dataset$sample_table[rownames(scrs$sites), , drop = FALSE])
			colnames(df_sites)[1:2] <- c("x", "y")
			
			multiplier <- vegan::ordiArrowMul(scrs$biplot)
			if(is.infinite(multiplier)){
					message("ordiArrowMul function returns infinite value for a multiplier to scale arrows. Use original values ...")
				multiplier <- 1
			}
			df_arrows <- scrs$biplot * multiplier
			colnames(df_arrows) <- c("x", "y")
			df_arrows <- as.data.frame(df_arrows)
			eigval <- res_ordination$CCA$eig/sum(res_ordination$CCA$eig)
			eigval <- round(100 * eigval, 1)
			# build the labels of all the constrained axes at one time, avoiding the case that only one 
			# constrained axis exists and the second label becomes "RDA2 [NA%]" in plot_ordination
			eigval <- paste0(self$ordination_method, seq_along(eigval), " [", eigval, "%]")
			if(length(eigval) < 2){
				eigval <- c(eigval, "")
			}

			if(self$ordination_method != "dbRDA"){
				scrs$biplot_spe <- scores(res_ordination, choices = c(1, 2), "sp", scaling = "species")
				df_species <- scrs$species
				colnames(df_species)[1:2] <- c("x", "y")
				multiplier_spe <- vegan::ordiArrowMul(scrs$biplot_spe)
				if(is.infinite(multiplier_spe)){
					message("ordiArrowMul function returns infinite value for a multiplier to scale arrows. Use original values ...")
					multiplier_spe <- 1
				}
				df_arrows_spe <- scrs$biplot_spe * multiplier_spe
				colnames(df_arrows_spe) <- c("x", "y")
				df_arrows_spe <- dropallfactors(cbind.data.frame(
					df_arrows_spe, 
					self$dataset$tax_table[rownames(df_arrows_spe), self$taxa_level, drop = FALSE]
					))
				df_arrows_spe %<>% .[!grepl("__$|__uncultured|sp$", .[, 3]), ]
				sorted_names <- df_arrows_spe %>% 
					{.[,1]^2 + .[,2]^2} %>% 
					`names<-`(rownames(df_arrows_spe)) %>% 
					sort(., decreasing = TRUE)
				
				if(!is.null(show_taxa)){
					if(show_taxa < nrow(df_arrows_spe)){
						df_arrows_spe %<>% .[names(sorted_names[1:show_taxa]), ]
					}
				}
			}else{
				df_species <- NULL
				df_arrows_spe <- NULL
			}
			if(adjust_arrow_length == TRUE){
				df_arrows[, 1:2] <- private$stand_fun(arr = df_arrows[, 1:2], ref = df_sites, min_perc = min_perc_env, max_perc = max_perc_env)
				if(self$ordination_method != "dbRDA"){
					df_arrows_spe[, 1:2] <- private$stand_fun(arr = df_arrows_spe[, 1:2], ref = df_sites, min_perc = min_perc_tax, max_perc = max_perc_tax)
				}
			}
			self$res_ordination_trans <- list(
				df_sites = df_sites, 
				df_arrows = df_arrows, 
				eigval = eigval, 
				df_species = df_species, 
				df_arrows_spe = df_arrows_spe
				)
			message('The result list is stored in object$res_ordination_trans ...')
			invisible(self)
		},
		#' @description
		#' plot ordination result.
		#'
		#' @param plot_color default NULL; a colname of \code{sample_table} to assign colors to different groups.
		#' @param plot_shape default NULL; a colname of \code{sample_table} to assign shapes to different groups.
		#' @param color_values default \code{RColorBrewer::brewer.pal}(8, "Dark2"); color pallete for different groups.
		#' @param shape_values default c(16, 17, 7, 8, 15, 18, 11, 10, 12, 13, 9, 3, 4, 0, 1, 2, 14); a vector for point shape types of groups, see ggplot2 tutorial.
		#' @param env_text_color default "black"; environmental variable text color.
		#' @param env_arrow_color default "grey30"; environmental variable arrow color.
		#' @param taxa_text_color default "firebrick1"; taxa text color.
		#' @param taxa_arrow_color default "firebrick1"; taxa arrow color.
		#' @param env_text_size default 3.7; environmental variable text size.
		#' @param taxa_text_size default 3; taxa text size.
		#' @param taxa_text_prefix default FALSE; whether show the prefix (e.g., g__) of taxonomic information in the text.
		#' @param taxa_text_italic default TRUE; "italic"; whether use "italic" style for the taxa text.
		#' @param plot_type default "point"; plotting type of samples;
		#' one or more elements of "point", "ellipse", "chull", "centroid" and "none"; "none" denotes nothing.
		#'   \describe{
		#'     \item{\strong{'point'}}{add point}
		#'     \item{\strong{'ellipse'}}{add confidence ellipse for points of each group}
		#'     \item{\strong{'chull'}}{add convex hull for points of each group}
		#'     \item{\strong{'centroid'}}{add centroid line of each group}
		#'   }
		#' @param point_size default 3; point size in plot when "point" is in \code{plot_type}.
		#'   \code{point_size} can also be a variable name in \code{sample_table}, such as "pH".
		#' @param point_alpha default .8; point transparency in plot when "point" is in \code{plot_type}.
		#' @param point_second default FALSE; whether plot the second group of points.
		#'   Only available when input \code{point_size} is numeric value.
		#' @param point_second_size default NULL; size value of the second type of point. Default means \code{point_size * 0.6}
		#' @param point_second_alpha default NULL; point transparency of the second type of point.
		#' @param point_second_color default NULL; a color value of the second type of point. If \code{NULL}, same with previous setting.
		#' @param centroid_segment_alpha default 0.6; segment transparency in plot when "centroid" is in \code{plot_type}.
		#' @param centroid_segment_size default 1; segment size in plot when "centroid" is in \code{plot_type}.
		#' @param centroid_segment_linetype default 3; an integer; the line type related with centroid in plot when "centroid" is in \code{plot_type}.
		#' @param ellipse_chull_fill default TRUE; whether fill colors to the area of ellipse or chull.
		#' @param ellipse_chull_alpha default 0.1; color transparency in the ellipse or convex hull depending on whether "ellipse" or "centroid" is in \code{plot_type}.
		#' @param ellipse_level default .9; confidence level of ellipse when "ellipse" is in \code{plot_type}.
		#' @param ellipse_type default "t"; ellipse type when "ellipse" is in \code{plot_type}; see type parameter in \code{stat_ellipse} function of ggplot2 package.
		#' @param add_sample_label default NULL; the column name in sample table, if provided, show the point name in plot.
		#' @param env_nudge_x default NULL; numeric vector to adjust the env text x axis position; passed to nudge_x parameter of \code{ggrepel::geom_text_repel} function;
		#'   default NULL represents automatic adjustment; the length must be same with the row number of \code{object$res_ordination_trans$df_arrows}. For example, 
		#'   if there are 5 env variables, env_nudge_x should be something like \code{c(0.1, 0, -0.2, 0, 0)}. 
		#'   Note that this parameter and env_nudge_y is generally used when the automatic text adjustment is not very well.
		#' @param env_nudge_y default NULL; numeric vector to adjust the env text y axis position; passed to nudge_y parameter of ggrepel::geom_text_repel function;
		#'   default NULL represents automatic adjustment; the length must be same with the row number of \code{object$res_ordination_trans$df_arrows}. For example, 
		#'   if there are 5 env variables, env_nudge_y should be something like \code{c(0.1, 0, -0.2, 0, 0)}.
		#' @param taxa_nudge_x default NULL; numeric vector to adjust the taxa text x axis position; passed to nudge_x parameter of ggrepel::geom_text_repel function;
		#'   default NULL represents automatic adjustment; the length must be same with the row number of \code{object$res_ordination_trans$df_arrows_spe}. For example, 
		#'   if 3 taxa are shown, taxa_nudge_x should be something like \code{c(0.3, -0.2, 0)}.
		#' @param taxa_nudge_y default NULL; numeric vector to adjust the taxa text y axis position; passed to nudge_y parameter of ggrepel::geom_text_repel function;
		#'   default NULL represents automatic adjustment; the length must be same with the row number of \code{object$res_ordination_trans$df_arrows_spe}. For example, 
		#'   if 3 taxa are shown, taxa_nudge_y should be something like \code{c(-0.2, 0, 0.4)}.
		#' @param ... paremeters passed to \code{geom_point} for controlling sample points.
		#' @return ggplot object.
		#' @examples
		#' \donttest{
		#' t1$cal_ordination(method = "RDA")
		#' t1$trans_ordination(adjust_arrow_length = TRUE, max_perc_env = 1.5)
		#' t1$plot_ordination(plot_color = "Group")
		#' t1$plot_ordination(plot_color = "Group", plot_shape = "Group", plot_type = c("point", "ellipse"))
		#' t1$plot_ordination(plot_color = "Group", plot_type = c("point", "chull"))
		#' t1$plot_ordination(plot_color = "Group", plot_type = c("point", "centroid"), 
		#' 	  centroid_segment_linetype = 1)
		#' t1$plot_ordination(plot_color = "Group", env_nudge_x = c(0.4, 0, 0, 0, 0, -0.2, 0, 0), 
		#' 	  env_nudge_y = c(0.6, 0, 0.2, 0.5, 0, 0.1, 0, 0.2))
		#' }
		plot_ordination = function(
			plot_color = NULL,
			plot_shape = NULL,
			color_values = RColorBrewer::brewer.pal(8, "Dark2"),
			shape_values = c(16, 17, 7, 8, 15, 18, 11, 10, 12, 13, 9, 3, 4, 0, 1, 2, 14),
			env_text_color = "black",
			env_arrow_color = "grey30",
			taxa_text_color = "firebrick1",
			taxa_arrow_color = "firebrick1",
			env_text_size = 3.7,
			taxa_text_size = 3,
			taxa_text_prefix = FALSE,
			taxa_text_italic = TRUE,
			plot_type = "point",
			point_size = 3,
			point_alpha = 0.8,
			point_second = FALSE,
			point_second_size = NULL,
			point_second_alpha = NULL,
			point_second_color = NULL,
			centroid_segment_alpha = 0.6,
			centroid_segment_size = 1,
			centroid_segment_linetype = 3,
			ellipse_chull_fill = TRUE,
			ellipse_chull_alpha = 0.1,
			ellipse_level = 0.9,
			ellipse_type = "t",
			add_sample_label = NULL,
			env_nudge_x = NULL,
			env_nudge_y = NULL,
			taxa_nudge_x = NULL,
			taxa_nudge_y = NULL,
			...
			){
			if(is.null(self$res_ordination_trans)){
				message("The res_ordination_trans is not found! Call the trans_ordination function automatically with empirical parameter settings ... ")
				self$trans_ordination(adjust_arrow_length = TRUE)
			}
			if(is.null(plot_color)){
				if(any(c("ellipse", "chull", "centroid") %in% plot_type)){
					stop("Plot ellipse or chull or centroid need groups! Please provide plot_color parameter!")
				}
			}
			if(! all(plot_type %in% c("point", "ellipse", "chull", "centroid", "none"))){
				stop("There maybe a typo in plot_type input! It must be one or more from 'point', 'ellipse', 'chull', 'centroid' and 'none'!")
			}
			df_sites <- self$res_ordination_trans$df_sites
			p <- ggplot()
			p <- p + theme_bw()
			p <- p + theme(panel.grid=element_blank())
			p <- p + geom_vline(xintercept = 0, linetype = "dashed", color = "grey80")
			p <- p + geom_hline(yintercept = 0, linetype = "dashed", color = "grey80")
			
			if(is.numeric(point_size)){
				if("point" %in% plot_type){
					p <- p + geom_point(
						data = df_sites, 
						aes_meco("x", "y", colour = plot_color, shape = plot_shape), 
						size = point_size,
						alpha = point_alpha,
						...
					)
					if(point_second){
						if(is.null(point_second_size)) point_second_size <- point_size * 3 / 5
						if(is.null(point_second_alpha)) point_second_alpha <- 1
						if(is.null(point_second_color)){
							p <- p + geom_point(data = df_sites, aes_meco("x", "y", colour = plot_color, shape = plot_shape), 
								alpha = point_second_alpha, size = point_second_size)
						}else{
							p <- p + geom_point(data = df_sites, aes_meco("x", "y", colour = plot_color, shape = plot_shape), 
								alpha = point_second_alpha, size = point_second_size, color = point_second_color)
						}
					}
				}
			}else{
				check_table_variable(df_sites, point_size, "point_size", "res_ordination_trans$df_sites")
				if("point" %in% plot_type){
					p <- p + geom_point(
						data = df_sites, 
						aes_meco("x", "y", colour = plot_color, shape = plot_shape, size = point_size), 
						alpha = point_alpha,
						...
					)
				}
			}
			
			env_text_data <- self$res_ordination_trans$df_arrows %>% dplyr::mutate(label = gsub("`", "", rownames(.)))
			p <- p + geom_segment(
				data = env_text_data, 
				aes(x = 0, y = 0, xend = x, yend = y), 
				arrow = arrow(length = unit(0.2, "cm")), 
				color = env_arrow_color
				)
			if(is.null(env_nudge_x) & is.null(env_nudge_y)){
				p <- p + ggrepel::geom_text_repel(
					data = env_text_data, 
					aes(x, y, label = label), 
					size = env_text_size, 
					color = env_text_color, 
					segment.color = "white"
				)
			}else{
				if(is.null(env_nudge_x)){
					env_nudge_x <- rep(0, nrow(env_text_data))
				}else{
					if(length(env_nudge_x) != nrow(env_text_data)){
						stop("The length of env_nudge_x not equal to the number of environmental variables !")
					}
					if(! inherits(env_nudge_x, "numeric")){
						stop("The env_nudge_x must be numeric !")
					}
				}
				if(is.null(env_nudge_y)){
					env_nudge_y <- rep(0, nrow(env_text_data))
				}else{
					if(length(env_nudge_y) != nrow(env_text_data)){
						stop("The length of env_nudge_y not equal to the number of environmental variables !")
					}
					if(! inherits(env_nudge_y, "numeric")){
						stop("The env_nudge_y must be numeric !")
					}
				}
				for(i in seq_len(nrow(env_text_data))){
					p <- p + ggrepel::geom_text_repel(data = env_text_data[i, ], aes(x, y, label = label), size = env_text_size, 
						color = env_text_color, segment.color = "white", nudge_x = env_nudge_x[i], nudge_y = env_nudge_y[i])
				}
			}
			if("centroid" %in% plot_type){
				centroid_xy <- data.frame(group = df_sites[, plot_color], x = df_sites[, "x"], y = df_sites[, "y"]) %>%
					dplyr::group_by(group) %>%
					dplyr::summarise(cx = mean(x), cy = mean(y)) %>%
					as.data.frame()
				combined_centroid_xy <- merge(df_sites, centroid_xy, by.x = plot_color, by.y = "group")
				p <- p + geom_segment(
					data = combined_centroid_xy, 
					aes_meco(x = "x", xend = "cx", y = "y", yend = "cy", colour = plot_color),
					alpha = centroid_segment_alpha, 
					linewidth = centroid_segment_size, 
					linetype = centroid_segment_linetype
				)
			}
			if(any(c("ellipse", "chull") %in% plot_type)){
				if(ellipse_chull_fill){
					ellipse_chull_fill_color <- plot_color
				}else{
					ellipse_chull_fill_color <- NULL
					ellipse_chull_alpha <- 0
				}
				mapping <- aes_meco(x = "x", y = "y", group = plot_color, colour = plot_color, fill = ellipse_chull_fill_color)
				if("ellipse" %in% plot_type){
					p <- p + ggplot2::stat_ellipse(
						mapping = mapping, 
						data = df_sites, 
						level = ellipse_level, 
						type = ellipse_type, 
						alpha = ellipse_chull_alpha, 
						geom = "polygon"
						)
				}
				if("chull" %in% plot_type){
					p <- p + ggpubr::stat_chull(
						mapping = mapping, 
						data = df_sites, 
						alpha = ellipse_chull_alpha,
						geom = "polygon"
						)
				}
				if(ellipse_chull_fill){
					p <- p + scale_fill_manual(values = color_values)
				}
			}
			if(!is.null(plot_color)){
				p <- p + scale_color_manual(values = color_values)
			}
			if(!is.null(plot_shape)){
				p <- p + scale_shape_manual(values = shape_values)
			}
			p <- p + xlab(self$res_ordination_trans$eigval[1]) + ylab(self$res_ordination_trans$eigval[2])
			
			if(self$ordination_method != "dbRDA"){
				df_arrows_spe1 <- self$res_ordination_trans$df_arrows_spe
				p <- p + geom_segment(
					data = df_arrows_spe1, 
					aes(x = 0, y = 0, xend = x, yend = y), 
					arrow = arrow(length = unit(0.2, "cm")), 
					color = taxa_arrow_color, 
					alpha = .6
					)
				if(! taxa_text_prefix){
					df_arrows_spe1[, self$taxa_level] %<>% gsub(".*__", "", .)
				}
				if(taxa_text_italic == TRUE){
					df_arrows_spe1[, self$taxa_level] %<>% paste0("italic('", .,"')")
				}
				if(is.null(taxa_nudge_x) & is.null(taxa_nudge_y)){
					p <- p + ggrepel::geom_text_repel(
						data = df_arrows_spe1, 
						aes_meco("x", "y", label = self$taxa_level), 
						size = taxa_text_size, 
						color = taxa_text_color, 
						segment.alpha = .01, 
						parse = TRUE
					)
				}else{
					if(is.null(taxa_nudge_x)){
						taxa_nudge_x <- rep(0, nrow(df_arrows_spe1))
					}else{
						if(length(taxa_nudge_x) != nrow(df_arrows_spe1)){
							stop("The length of taxa_nudge_x not equal to the number of taxa shown in the plot !")
						}
						if(! inherits(taxa_nudge_x, "numeric")){
							stop("The taxa_nudge_x must be numeric !")
						}
					}
					if(is.null(taxa_nudge_y)){
						taxa_nudge_y <- rep(0, nrow(df_arrows_spe1))
					}else{
						if(length(taxa_nudge_y) != nrow(df_arrows_spe1)){
							stop("The length of taxa_nudge_y not equal to the number of taxa shown in the plot !")
						}
						if(! inherits(taxa_nudge_y, "numeric")){
							stop("The taxa_nudge_y must be numeric !")
						}
					}
					for(j in seq_len(nrow(df_arrows_spe1))){
						p <- p + ggrepel::geom_text_repel(data = df_arrows_spe1[j, ], aes_meco("x", "y", label = self$taxa_level), size = taxa_text_size, 
							color = taxa_text_color, segment.alpha = .01, parse = TRUE, nudge_x = taxa_nudge_x[j], nudge_y = taxa_nudge_y[j])
					}
				}
			}
			if(!is.null(add_sample_label)){
				p <- p + ggrepel::geom_text_repel(
					data = df_sites,
					mapping = aes_meco(x = "x", y = "y", label = add_sample_label)
					)
			}
			p
		},
		#' @description
		#' Variation partitioning analysis (VPA) to quantify the contributions of different groups of environmental variables
		#' to the community variation, based on the \code{varpart} function of \code{vegan} package.
		#'
		#' @param env_group default NULL; a named list with 2 to 4 elements; the names represent the groups of environmental variables, 
		#'   and the values are the character vectors of the environmental variable names in each group; 
		#'   the variables must be the colnames of \code{object$data_env}.
		#'   For example, \code{list(Climate = c("Temperature", "Precipitation"), Soil = c("TOC", "pH"))}.
		#' @param use_measure default "bray"; a name of beta diversity matrix used as the community data (distance-based VPA, i.e. dbRDA-based);
		#'   if it is NULL together with \code{add_matrix}, the taxa abundance table is used (RDA-based VPA).
		#' @param add_matrix default NULL; an additional distance matrix provided directly; has a higher priority than \code{use_measure}.
		#' @param taxa_level default NULL; the taxonomic level used as the community data when \code{use_measure} and \code{add_matrix} are both NULL;
		#'   default NULL uses "Genus" level automatically (or "OTU" when Genus is not found in tax_table); same with the \code{taxa_level} parameter of \code{cal_ordination} function.
		#' @param taxa_filter_thres default NULL; relative abundance threshold used to filter taxa; same with \code{cal_ordination} function.
		#' @param ... other parameters passed to \code{varpart} function of \code{vegan} package,
		#'   such as \code{transfo = "hellinger"}, \code{scale}, \code{permutations} and \code{chisquare = TRUE} (for CCA-based VPA).
		#' @return \code{res_vpa} (the result of \code{vegan::varpart}) and \code{vpa_group} (the names of variable groups) stored in the object.
		#' @examples
		#' \dontrun{
		#' t1$cal_vpa(env_group = list(Climate = c("Temperature", "Precipitation"), 
		#'   Soil = c("TOC", "pH"), Nutrient = c("NH4", "NO3", "TN")))
		#' t1$cal_vpa(env_group = list(Climate = c("Temperature", "Precipitation"), 
		#'   Soil = c("TOC", "pH")), use_measure = NULL, taxa_level = "Genus")
		#' }
		cal_vpa = function(
			env_group = NULL,
			use_measure = "bray",
			add_matrix = NULL,
			taxa_level = NULL,
			taxa_filter_thres = NULL,
			...
			){
			if(is.null(self$data_env)){
				stop("The data_env is NULL! Please check the data input when creating the object !")
			}
			env_data <- private$check_numeric(self$data_env)
			if(is.null(env_group)){
				stop("The env_group parameter must be provided! It must be a named list with 2 to 4 groups of environmental variables!")
			}
			if(!is.list(env_group)){
				stop("The env_group parameter must be a list!")
			}
			if(is.null(names(env_group)) || any(names(env_group) == "")){
				stop("Each group in the env_group parameter must have a name!")
			}
			if(length(env_group) < 2 || length(env_group) > 4){
				stop("The number of groups in env_group must be 2 to 4 according to the limit of vegan::varpart function!")
			}
			if(any(duplicated(names(env_group)))){
				stop("The group names in the env_group parameter must be unique!")
			}
			for(i in names(env_group)){
				if(!is.character(env_group[[i]]) || length(env_group[[i]]) == 0){
					stop("The values of each group in env_group must be non-empty character vectors of environmental variable names!")
				}
				if(!all(env_group[[i]] %in% colnames(env_data))){
					stop("The variables (", paste0(env_group[[i]][! env_group[[i]] %in% colnames(env_data)], collapse = "; "), 
						") in the group ", i, " are not found in the object$data_env! Please check the input!")
				}
			}
			if(!is.null(add_matrix) || !is.null(use_measure)){
				# distance-based VPA (dbRDA)
				if(!is.null(add_matrix)){
					use_matrix <- add_matrix
					message("Use the additional distance matrix provided for VPA ...")
				}else{
					if(is.null(self$dataset)){
						stop("No dataset is found in the object! Please provide the dataset when creating the object or use add_matrix parameter!")
					}
					if(is.null(self$dataset$beta_diversity)){
						message("The beta_diversity in dataset is NULL; try to calculate it ...")
						self$dataset$cal_betadiv(unifrac = FALSE)
						message("Calculating done ...")
					}
					if(! use_measure %in% names(self$dataset$beta_diversity)){
						stop("Please make sure use_measure: ", use_measure, " is in the dataset$beta_diversity!")
					}
					use_matrix <- self$dataset$beta_diversity[[use_measure]]
					message("Use ", use_measure, " in dataset$beta_diversity for VPA ...")
				}
				Y <- as.dist(use_matrix[rownames(env_data), rownames(env_data)])
			}else{
				# taxa abundance table based VPA (RDA)
				if(is.null(self$dataset)){
					stop("The dataset in the object is NULL! Please provide the dataset when creating the object!")
				}
				if(is.null(taxa_level)){
					if("Genus" %in% colnames(self$dataset$tax_table)){
						taxa_level <- "Genus"
						message("No taxa_level provided; use Genus level automatically !")
					}else{
						taxa_level <- "OTU"
						message("No taxa_level provided; use otu_table as the feature abundance input!")
					}
				}
				if(taxa_level == "OTU"){
					use_abund <- self$dataset$otu_table
				}else{
					check_tax_level(taxa_level, self$dataset)
					newdat <- self$dataset$merge_taxa(taxa_level)
					use_abund <- newdat$otu_table
				}
				if(!is.null(taxa_filter_thres)){
					use_abund <- use_abund[rowSums(use_abund)/sum(use_abund) > taxa_filter_thres, , drop = FALSE]
				}
				Y <- as.data.frame(t(use_abund))
				# make the samples of env data consistent with the community data
				env_data <- env_data[rownames(Y), , drop = FALSE]
			}
			env_groups <- lapply(env_group, function(x) env_data[, x, drop = FALSE])
			switch(as.character(length(env_groups)),
				"2" = res_vpa <- varpart(Y, env_groups[[1]], env_groups[[2]], ...),
				"3" = res_vpa <- varpart(Y, env_groups[[1]], env_groups[[2]], env_groups[[3]], ...),
				"4" = res_vpa <- varpart(Y, env_groups[[1]], env_groups[[2]], env_groups[[3]], env_groups[[4]], ...)
			)
			self$res_vpa <- res_vpa
			self$vpa_group <- names(env_group)
			message('The VPA result is stored in object$res_vpa ...')
			invisible(self)
		},
		#' @description
		#' Plot the VPA result using the Venn diagram or UpSet plot based on the \code{trans_venn} class of the package.
		#' The values shown in the plot are the percentages of the total community variation explained by each fraction.
		#'
		#' @param use_plot default "venn"; "venn" for the classic VPA Venn diagram (\code{plot_venn} function of \code{\link{trans_venn}} class)
		#'   or "bar" for the UpSet plot (\code{plot_bar} function of \code{\link{trans_venn}} class).
		#' @param digits default 2; the number of decimal digits of the percentage values shown in the plot.
		#' @param show_residual default TRUE; whether show the residual fraction (unexplained variation) in the plot;
		#'   for \code{use_plot = "venn"}, the residual is shown as a text in the blank area of the Venn diagram;
		#'   for \code{use_plot = "bar"}, the residual is only printed as a message because the UpSet plot has no place for the annotation text.
		#' @param residual_text_position default NULL; a numeric vector with two values used to customize the residual text position;
		#'   default NULL uses an automatic position according to the number of variable groups; only used when \code{use_plot = "venn"}.
		#' @param ... other parameters passed to \code{plot_venn} function (when \code{use_plot = "venn"}), such as \code{color_circle},
		#'   \code{fill_color}, \code{alpha}, \code{text_size} and \code{text_name_size},
		#'   or \code{plot_bar} function (when \code{use_plot = "bar"}) of \code{\link{trans_venn}} class,
		#'   such as \code{up_y_title}, \code{left_plot}, \code{sort_samples}, \code{bottom_point_size} and \code{left_bar_fill}.
		#' @return ggplot object. The created \code{trans_venn} object is also stored in \code{object$res_vpa_venn}
		#'   for the further use, such as \code{object$res_vpa_venn$plot_bar()}.
		#' @examples
		#' \dontrun{
		#' t1$cal_vpa(env_group = list(Climate = c("Temperature", "Precipitation"), 
		#'   Soil = c("TOC", "pH"), Nutrient = c("NH4", "NO3", "TN")))
		#' t1$plot_vpa()
		#' t1$plot_vpa(use_plot = "bar")
		#' }
		plot_vpa = function(
			use_plot = "venn",
			digits = 2,
			show_residual = TRUE,
			residual_text_position = NULL,
			...
			){
			if(is.null(self$res_vpa)){
				stop("Please first run cal_vpa function to obtain the VPA result!")
			}
			if(! use_plot %in% c("venn", "bar")){
				stop("Provided parameter use_plot must be 'venn' or 'bar'!")
			}
			group_names <- self$vpa_group
			frac_res <- private$vpa_fractions(res_vpa = self$res_vpa, group_names = group_names)
			use_frac <- frac_res$frac
			if(any(grepl("&", group_names, fixed = TRUE))){
				stop("The group names in env_group must not contain the '&' character for the plot!")
			}
			# create the dummy feature table: rows = fractions, columns = variable groups
			dummy_matrix <- matrix(0, nrow = length(use_frac), ncol = length(group_names),
				dimnames = list(names(use_frac), group_names))
			for(i in rownames(dummy_matrix)){
				dummy_matrix[i, strsplit(i, "&", fixed = TRUE)[[1]]] <- 1
			}
			tmp_venn <- suppressMessages(trans_venn$new(dataset = dummy_matrix))
			use_values <- round(100 * use_frac, digits)
			if(any(is.na(use_values[rownames(tmp_venn$data_summary)]))){
				stop("Failed to match the VPA fractions with the venn regions! ",
					"Please check whether the group names contain the '&' character!")
			}
			tmp_venn$data_summary$Counts <- use_values[rownames(tmp_venn$data_summary)]
			# replace the region count with the total variation explained by each group,
			# so that the left bar plot in plot_bar function shows the total contribution of each group
			group_total <- as.vector(use_frac %*% dummy_matrix)
			names(group_total) <- group_names
			tmp_venn$data_samplesum <- round(100 * group_total, digits)
			self$res_vpa_venn <- tmp_venn
			if(use_plot == "venn"){
				plot_args <- list(...)
				if(show_residual && !is.null(frac_res$residual)){
					if(is.null(plot_args$other_text_show)){
						plot_args$other_text_show <- paste0("Residuals\n", round(100 * frac_res$residual, digits), "%")
						if(is.null(residual_text_position)){
							# empirical free positions for 2-4 groups
							residual_text_position <- switch(as.character(length(group_names)),
								"2" = c(5, 3.2),
								"3" = c(2.5, 1.5),
								"4" = c(5, 9)
							)
						}
						plot_args$other_text_position <- residual_text_position
					}
				}
				do.call(tmp_venn$plot_venn, plot_args)
			}else{
				if(show_residual && !is.null(frac_res$residual)){
					message("Residuals (unexplained variation): ", round(100 * frac_res$residual, digits), "%")
				}
				plot_args <- list(...)
				if(is.null(plot_args$up_y_title)){
					plot_args$up_y_title <- "Explained variation (%)"
				}
				do.call(tmp_venn$plot_bar, plot_args)
			}
		},
		#' @description
		#' Mantel test between beta diversity matrix and environmental data.
		#'
		#' @param partial_mantel default FALSE; whether use partial mantel test; If TRUE, use other all measurements as the zdis in each calculation.
		#' @param add_matrix default NULL; additional distance matrix provided when the beta diversity matrix in the dataset is not used.
		#' @param use_measure default NULL; a name of beta diversity matrix. If necessary and not provided, use the first beta diversity matrix.
		#' @param method default "pearson"; one of "pearson", "spearman" and "kendall"; correlation method; see method parameter in \code{vegan::mantel} function.
		#' @param p_adjust_method default "fdr"; p.adjust method; see method parameter of \code{p.adjust} function for available options.
		#' @param by_group default NULL; one column name or number in sample_table; used to perform mantel test for different groups separately.
		#' @param ... paremeters passed to \code{mantel} of vegan package.
		#' @return \code{res_mantel} in object.
		#' @examples
		#' \donttest{
		#' t1$cal_mantel(use_measure = "bray")
		#' t1$cal_mantel(partial_mantel = TRUE, use_measure = "bray")
		#' }
		cal_mantel = function(
			partial_mantel = FALSE, 
			add_matrix = NULL, 
			use_measure = NULL, 
			method = "pearson", 
			p_adjust_method = "fdr",
			by_group = NULL,
			...
			){
			if(is.null(self$dataset) & is.null(add_matrix)){
				stop("No beta diversity data found! please see add_matrix parameter or provide dataset when creating the object!")
			}
			if(is.null(self$data_env)){
				stop("The data_env is NULL! Please check the data input when creating the object !")
			}
			if(!is.null(by_group)){
				# the by_group parameter needs the sample_table to obtain the grouping information
				if(is.null(self$dataset)){
					stop("The by_group parameter requires a dataset in the object! Please provide dataset when creating the object !")
				}
				if(is.character(by_group)){
					check_table_variable(self$dataset$sample_table, by_group, "by_group", "object$dataset$sample_table")
				}
			}
			env_data <- self$data_env
			env_data <- private$check_numeric(env_data)
			
			if(partial_mantel){
				if(ncol(env_data) == 1){
					partial_mantel <- FALSE
					message("There is only one environmental factor! Automatically set partial_mantel = FALSE ...")
				}
			}
			if(is.null(add_matrix)){
				if(is.null(self$dataset$beta_diversity)){
					message("The beta_diversity in dataset is NULL; try to calculate it ...")
					self$dataset$cal_betadiv(unifrac = FALSE)
					message("Calculating done ...")
				}
				if(!is.null(use_measure)){
					use_matrix <- self$dataset$beta_diversity[[use_measure]]
				}else{
					use_matrix <- self$dataset$beta_diversity[[1]]
				}
			}else{
				use_matrix <- add_matrix
			}

			if(is.null(by_group)){
				veg_dist <- as.dist(use_matrix[rownames(env_data), rownames(env_data)])
				res_mantel <- private$mantel_test(env = env_data, veg = veg_dist, partial_mantel = partial_mantel, method = method, 
					p_adjust_method = p_adjust_method, by_group = by_group, ...)
			}else{
				res_mantel <- data.frame()
				all_groups <- self$dataset$sample_table %>% dropallfactors %>% .[, by_group] %>% unique
				for(k in all_groups){
					use_sample_names <- self$dataset$sample_table %>% .[.[, by_group] == k, , drop = FALSE] %>% rownames
					# only the samples that are also in the environmental data can be used
					use_sample_names <- intersect(use_sample_names, rownames(env_data))
					if(length(use_sample_names) < 3){
						message("Skip the group '", k, "' in the by_group: ", by_group, ", as only ", length(use_sample_names), 
							" sample(s) are available (at least 3 samples are needed for the mantel test) ...")
						next
					}
					use_env_data <- env_data[use_sample_names, , drop = FALSE]
					use_veg_dist <- as.dist(use_matrix[use_sample_names, use_sample_names])
					tmp_res <- private$mantel_test(env = use_env_data, veg = use_veg_dist, partial_mantel = partial_mantel, 
						method = method, p_adjust_method = p_adjust_method, by_group = k, ...)
					res_mantel %<>% rbind(., tmp_res)
				}
				if(nrow(res_mantel) == 0){
					stop("No group has enough samples (>= 3) for the mantel test! Please check the by_group parameter input !")
				}
			}
			self$res_mantel <- res_mantel
			message('The result is stored in object$res_mantel ...')
			invisible(self)
		},
		#' @description
		#' Calculate the correlations between taxonomic abundance and environmental variables.
		#' Actually, it can also be applied to other correlation between any two variables from two tables.
		#'
		#' @param use_data default "Genus"; "Genus", "all" or "other"; 
		#'    "Genus" or other taxonomic names (e.g., "Phylum", "ASV"): invoke taxonomic abundance table in \code{taxa_abund} list of the \code{microtable} object; 
		#'    "all": merge all the taxonomic abundance tables in \code{taxa_abund} list into one; "other": provide additional taxa names by assigning \code{other_taxa} parameter.
		#' @param method default "pearson"; "pearson", "spearman", "kendall" or "maaslin"; correlation method.
		#' 	  "pearson", "spearman" or "kendall" all refer to the correlation analysis based on the \code{cor.test} function in R.
		#' 	  "maaslin" is the method in \code{maaslin3} package for finding associations between metadata and potentially high-dimensional microbial multi-omics data.
		#' @param partial default FALSE; whether perform partial correlation based on the \code{ppcor} package. 
		#' 	  Available when \code{method} is "pearson", "spearman" or "kendall".
		#' @param partial_fix default NULL; selected environmental variable names used as third group of variables in all the partial correlations. 
		#' 	  If NULL; all the variables (except the one for correlation) in the environmental data will be used as the third group of variables.
		#' 	  Otherwise, the function will control for the provided variables (one or more) in all the partial correlations, 
		#' 	  and the variables in \code{partial_fix} will not be employed anymore in the correlation analysis.
		#' @param add_abund_table default NULL; additional abundance table to be used. Row names must be sample names.
		#' 	  When it is provided, the \code{use_data} parameter will no longer take effect; in other words, the abundance provided here has a higher priority.
		#' @param filter_thres default 0; the abundance threshold, such as 0.0005 when the input is relative abundance.
		#' 	  The features with abundances lower than filter_thres will be filtered. This parameter cannot be applied when add_abund_table parameter is provided.
		#' @param filter_unknown default TRUE; Whether filter out the unknown taxa ending with "__".
		#' @param use_taxa_num default NULL; integer; a number used to select high abundant taxa; only useful when \code{use_data} parameter is a taxonomic level, e.g., "Genus".
		#' @param other_taxa default NULL; character vector containing a series of feature names; available when \code{use_data = "other"}; 
		#' 	  provided names should be standard full names used to select taxa from all the tables in \code{taxa_abund} list of the \code{microtable} object;
		#' 	  please refer to the example.
		#' @param p_adjust_method default "fdr"; p.adjust method; see method parameter of \code{p.adjust} function for available options.
		#' 	  \code{p_adjust_method = "none"} can disable the p value adjustment.
		#' @param p_adjust_type default "All"; "All", "Taxa" or "Env"; P value adjustment type.
		#' 	  "Env": adjustment for each environmental variable separately; 
		#' 	  "Taxa": adjustment for each taxon separately; 
		#' 	  "All": adjustment for all the data together no matter whether \code{by_group} is provided.
		#' @param by_group default NULL; one column name or number in sample_table; calculate correlations for different groups separately.
		#' @param group_use default NULL; numeric or character vector to select one column in sample_table for selecting samples; together with group_select.
		#' @param group_select default NULL; the group name used; remain samples within the group.
		#' @param taxa_name_full default TRUE; Whether use the complete taxonomic name of taxa.
		#' @param complete_cases default FALSE; Whether use \code{complete.cases} function to remove rows with missing values.
		#' @param maaslin_output_folder default "tmp_output"; the temporary folder used to save the output files of maaslin.
		#' @param cor_method deprecated. Please use \code{method} argument instead.
		#' @param tmp_output_maaslin deprecated. Please use \code{maaslin_output_folder} argument instead.
		#' @param tmp_input_maaslin deprecated. This parameter is no longer needed.
		#' @param ... parameters passed to \code{maaslin3} function of \code{maaslin3} package.
		#' @return \code{res_cor} stored in the object.
		#' @examples
		#' \donttest{
		#' t2 <- trans_diff$new(dataset = dataset, method = "rf", group = "Group", rf_taxa_level = "Genus")
		#' t1 <- trans_env$new(dataset = dataset, add_data = env_data_16S[, 4:11])
		#' t1$cal_cor(use_data = "other", p_adjust_method = "fdr", other_taxa = t2$res_diff$Taxa[1:40])
		#' }
		cal_cor = function(
			use_data = c("Genus", "all", "other")[1],
			method = c("pearson", "spearman", "kendall", "maaslin")[1],
			partial = FALSE,
			partial_fix = NULL,
			add_abund_table = NULL,
			filter_thres = 0,
			filter_unknown = TRUE,
			use_taxa_num = NULL,
			other_taxa = NULL,
			p_adjust_method = "fdr",
			p_adjust_type = c("All", "Taxa", "Env")[1],
			by_group = NULL,
			group_use = NULL,
			group_select = NULL,
			taxa_name_full = TRUE,
			complete_cases = FALSE,
			maaslin_output_folder = "tmp_output",
			cor_method = deprecated(),
			tmp_output_maaslin = deprecated(),
			tmp_input_maaslin = deprecated(),
			...
			){
			if(is.null(self$data_env)){
				stop("The data_env is NULL! Please check the data input when create the object !")
			}
			env_data <- self$data_env
			
			if(lifecycle::is_present(cor_method)) {
				lifecycle::deprecate_warn("1.14.1", "cal_cor(cor_method)", "cal_cor(method)")
				method <- cor_method
			}
			if(lifecycle::is_present(tmp_output_maaslin)) {
				lifecycle::deprecate_warn("2.1.0", "cal_cor(tmp_output_maaslin)", "cal_cor(maaslin_output_folder)")
				maaslin_output_folder <- tmp_output_maaslin
			}
			if(method %in% c("maaslin2", "maaslin3")){
				method <- "maaslin"
			}
			method <- match.arg(method, c("pearson", "spearman", "kendall", "maaslin"))
			p_adjust_type <- match.arg(p_adjust_type, c("All", "Taxa", "Env"))
			
			if(method != "maaslin"){
				env_data <- private$check_numeric(env_data)
			}
			if(!is.null(add_abund_table)){
				if(!any(rownames(add_abund_table) %in% rownames(env_data))){
					stop("Please check provided add_abund_table! Row names of add_abund_table must be sample names!")
				}
				# the final sample number is determined by the intersection of add_abund_table and env_data; 
				# tell the user how many samples are actually used when they are not identical
				use_sample_overlap <- intersect(rownames(add_abund_table), rownames(env_data))
				if(length(use_sample_overlap) < nrow(add_abund_table)){
					message(length(use_sample_overlap), " of ", nrow(add_abund_table), 
						" sample(s) in add_abund_table are used for the correlation analysis after intersecting with the environmental data ...")
				}
				abund_table <- add_abund_table
			}else{
				check_taxa_abund(self$dataset)
				if(use_data %in% names(self$dataset$taxa_abund)){
					abund_table <- self$dataset$taxa_abund[[use_data]]
				}else{
					if(!grepl("all|other", use_data, ignore.case = TRUE)){
						stop("Unknown use_data parameter input!")
					}
					abund_table <- do.call(rbind, unname(self$dataset$taxa_abund))
					# the same feature name may appear in more than one taxonomic table, so keep the first occurrence
					if(anyDuplicated(rownames(abund_table))){
						message(sum(duplicated(rownames(abund_table))), 
							" duplicated feature name(s) found after merging all the taxonomic tables; keep the first occurrence ...")
						abund_table <- abund_table[!duplicated(rownames(abund_table)), , drop = FALSE]
					}
					if(use_data == "other"){
						if(is.null(other_taxa)){
							stop("The other_taxa parameter must be provided when use_data = 'other'!")
						}
						if(any(is.na(other_taxa))){
							other_taxa %<>% .[!is.na(.)]
							message("NA is found in provided other_taxa. Filter out NA ...")
						}
						other_taxa <- unique(other_taxa)
						missing_taxa <- setdiff(other_taxa, rownames(abund_table))
						if(length(missing_taxa) > 0){
							message(length(missing_taxa), " provided taxon/taxa not found in the abundance table and ignored: ", 
								paste0(head(missing_taxa, 10), collapse = "; "), if(length(missing_taxa) > 10) " ..." else "")
						}
						other_taxa <- intersect(other_taxa, rownames(abund_table))
						if(length(other_taxa) == 0){
							stop("Provided other_taxa is unavailable! Please check the taxonomic information in other_taxa parameter!")
						}
						abund_table <- abund_table[other_taxa, , drop = FALSE]
					}
				}
				if(filter_unknown){
					abund_table %<>% .[!grepl("__$", rownames(.)), ]
				}
				if(nrow(abund_table) == 0){
					stop("No available feature! Please check the input data!")
				}
				filter_output <- filter_lowabund_feature(abund_table = abund_table, filter_thres = filter_thres)
				abund_table <- filter_output$abund_table
				if(use_data %in% names(self$dataset$taxa_abund) & !is.null(use_taxa_num)){
					if(nrow(abund_table) > use_taxa_num){
						abund_table %<>% .[1:use_taxa_num, ] 
					}
				}
				abund_table %<>% t %>% as.data.frame
			}
			# filter samples by one group
			if(!is.null(group_use)){
				if(is.null(group_select)){
					stop("You select group_use parameter, but no group_select parameter provided!")
				}
				if(is.null(self$dataset)){
					stop("The group_use parameter requires a dataset in the object! Please provide dataset when creating the object !")
				}
				check_table_variable(self$dataset$sample_table, group_use, "group_use", "object$dataset$sample_table")
				sel_sample_names <- self$dataset$sample_table %>% 
					.[.[, group_use] %in% group_select, ] %>% 
					rownames
				sel_sample_names <- intersect(sel_sample_names, rownames(abund_table))
				if(length(sel_sample_names) == 0){
					stop("No sample is selected by the group_use and group_select parameters! Please check the input values !")
				}
				abund_table %<>% .[sel_sample_names, , drop = FALSE]
			}
			env_data %<>% .[rownames(.) %in% rownames(abund_table), , drop = FALSE]
			abund_table %<>% .[rownames(env_data), , drop = FALSE]
			if(method == "maaslin"){
				if(!requireNamespace("maaslin3", quietly = TRUE)){
					stop("Please first install maaslin3 with the command: install.packages('maaslin3') !")
				}
				fit_data <- maaslin3::maaslin3(abund_table, env_data, output = maaslin_output_folder, ...)
				res_path <- file.path(maaslin_output_folder, "all_results.tsv")
				if(!file.exists(res_path)){
					stop("The result file '", res_path, "' is not found! Please check the ", 
						"maaslin_output_folder parameter and whether maaslin3 finished successfully !")
				}
				res <- read.delim(res_path)
				
				colnames(res)[colnames(res) == "model"] <- "by_group"
				colnames(res)[colnames(res) == "feature"] <- "Taxa"
				colnames(res)[colnames(res) == "metadata"] <- "Env"
				colnames(res)[colnames(res) == "pval_joint"] <- "Pvalue"
				colnames(res)[colnames(res) == "qval_joint"] <- "AdjPvalue"
			}else{
				if(is.null(by_group)){
					groups <- rep("All", nrow(env_data))
				}else{
					if(is.null(self$dataset)){
						stop("The by_group parameter requires a dataset in the object! Please provide dataset when creating the object !")
					}
					if(is.character(by_group)){
						check_table_variable(self$dataset$sample_table, by_group, "by_group", "object$dataset$sample_table")
					}
					# the grouping values must be extracted in the order of the samples that are finally used;
					# using the whole sample_table will lead to the inconsistent length and empty groups 
					# when the samples are filtered by group_use/group_select or add_abund_table
					groups <- self$dataset$sample_table[rownames(env_data), by_group] %>% as.character
					message("Perform correlation by the groups in ", by_group, " of sample_table, respectively ...")
					# a group with less than 3 samples can not be used for the correlation; skip it with a message
					group_tab <- table(groups)
					small_groups <- names(group_tab)[group_tab < 3]
					if(length(small_groups) > 0){
						message("Skip the group(s) with less than 3 samples in the by_group: ", 
							paste0(small_groups, " (n = ", as.integer(group_tab[small_groups]), ")", collapse = "; "), " ...")
						keep_groups <- ! groups %in% small_groups
						groups <- groups[keep_groups]
						abund_table <- abund_table[keep_groups, , drop = FALSE]
						env_data <- env_data[keep_groups, , drop = FALSE]
					}
					if(length(groups) == 0){
						stop("No group has enough samples (>= 3) for the correlation analysis! Please check the by_group parameter input !")
					}
				}
				comb_names <- expand.grid(unique(groups), colnames(abund_table), colnames(env_data)) %>% 
					t %>% 
					as.data.frame(stringsAsFactors = FALSE)
				if(partial){
					if(!requireNamespace("ppcor", quietly = TRUE)){
						stop("Please first install ppcor with the command: install.packages('ppcor') !")
					}
					message("Conduct partial correlation ...")
					if(is.null(partial_fix)){
						res <- sapply(comb_names, function(x){
							input_partial <- cbind.data.frame(abund_table[groups == x[1], x[2], drop = FALSE], env_data[groups == x[1], ])
							raw_res <- ppcor::pcor(input_partial, method = method)
							c(x, Correlation = raw_res$estimate[x[2], x[3]], Pvalue = raw_res$p.value[x[2], x[3]])
							}
						)
					}else{
						if(!all(partial_fix %in% colnames(env_data))){
							stop("Please provide correct partial_fix! Must be environmental variable names!")
						}
						comb_names <- comb_names[, !(unlist(comb_names[3, ]) %in% partial_fix)]
						res <- sapply(comb_names, function(x){
							input_partial <- cbind.data.frame(abund_table[groups == x[1], x[2], drop = FALSE], env_data[groups == x[1], x[3], drop = FALSE], 
								env_data[groups == x[1], partial_fix, drop = FALSE])
							raw_res <- ppcor::pcor(input_partial, method = method)
							c(x, Correlation = raw_res$estimate[x[2], x[3]], Pvalue = raw_res$p.value[x[2], x[3]])
							}
						)
					}
				}else{
					res <- sapply(comb_names, function(x){
						suppressWarnings(cor.test(abund_table[groups == x[1], x[2]], env_data[groups == x[1], x[3]], method = method)) %>%
						{c(x, Correlation = unname(.$estimate), Pvalue = unname(.$p.value))}
						}
					)
				}
				res %<>% t %>% as.data.frame(stringsAsFactors = FALSE)
				colnames(res) <- c("by_group", "Taxa", "Env", "Correlation","Pvalue")
				res$Pvalue %<>% as.numeric
				res$Correlation %<>% as.numeric
				res$AdjPvalue <- rep(0, nrow(res))
				if(p_adjust_type == "All"){
					res$AdjPvalue <- p.adjust(res$Pvalue, method = p_adjust_method)
				}else{
					choose_col <- which(c("Taxa", "Env") %in% p_adjust_type) + 1
					for_select <- comb_names[choose_col, ] %>% unlist %>% unique
					# p value adjustment separately
					for(i in for_select){
						row_sel <- res[, p_adjust_type] == i
						res$AdjPvalue[row_sel] <- p.adjust(res[row_sel, "Pvalue"], method = p_adjust_method)
					}
				}
			}
			res$Significance <- generate_p_siglabel(res$AdjPvalue)
			if(complete_cases){
				res <- res[complete.cases(res), ]
			}
			if(taxa_name_full == FALSE){
				res$Taxa %<>% gsub(".*__(.*?)$", "\\1", .)
			}
			self$res_cor <- res
			message('The correlation result is stored in object$res_cor ...')
			self$cal_cor_method <- method
			invisible(self)
		},
		#' @description
		#' Plot correlation heatmap.
		#'
		#' @param color_vector default \code{c("#053061", "white", "#A50026")}; colors with only three values representing low, middle and high values.
		#' @param color_palette default NULL; a customized palette with more color values to be used instead of the parameter \code{color_vector}.
		#' @param filter_feature default NULL; character vector; used to filter features that only have labels in the \code{filter_feature} vector. 
		#'   For example, \code{filter_feature = ""} can be used to remove features that only have "", no any "*".
		#' @param filter_env default NULL; character vector; used to filter environmental variables that only have labels in the \code{filter_env} vector. 
		#'   For example, \code{filter_env = ""} can be used to remove features that only have "", no any "*".
		#' @param keep_full_name default FALSE; whether use the complete taxonomic name.
		#' @param keep_prefix default TRUE; whether retain the taxonomic prefix.
		#' @param text_y_order default NULL; character vector; customized text for y axis; shown in the plot from the top down. 
		#'   The input should be consistent with the feature names in the \code{res_cor} table.
		#' @param text_x_order default NULL; character vector; customized text for x axis.
		#' @param xtext_angle default 30; number ranging from 0 to 90; used to adjust x axis text angle. 
		#' @param xtext_size default 10; x axis text size.
		#' @param xtext_color default "black"; x axis text color.
		#' @param ytext_italic default FALSE; whether use italic for y axis text.
		#' @param ytext_size default NULL; y axis text size. NULL means default ggplot2 value.
		#' @param ytext_color default "black"; y axis text color.
		#' @param ytext_position default "right"; "left" or "right"; the y axis text position.
		#' @param sig_label_size default 4; the size of significance label shown in the cell.
		#' @param font_family default NULL; font family used.
		#' @param legend_title default NULL; legend title; default NULL means 'Pearson' for pearson method and 'Spearman' for spearman method.
		#' @param cluster_ggplot default "none"; add clustering dendrogram for \code{ggplot2} based heatmap. Available options: "none", "row", "col" or "both". 
		#'   "none": no any clustering used; "row": add clustering for rows; "col": add clustering for columns; "both": add clustering for both rows and columns.
		#' @param cluster_height_rows default 0.2, the dendrogram plot height for rows; available when \code{cluster_ggplot} is not "none".
		#' @param cluster_height_cols default 0.2, the dendrogram plot height for columns; available when \code{cluster_ggplot} is not "none".
		#' @param na.value default "grey50"; the color for the missing values.
		#' @param trans default "identity"; the transformation for continuous scales in the legend; 
		#' 	 see the \code{trans} item in \code{ggplot2::scale_colour_gradientn}.
		#' @param ylab_type_italic deprecated. Please use \code{ytext_italic} argument instead.
		#' @param text_y_position deprecated. Please use \code{ytext_position} argument instead.
		#' @param ... paremeters passed to \code{ggplot2::geom_tile}.
		#' @return ggplot2 object, or aplot object when cluster_ggplot is not default "none".
		#' @examples
		#' \donttest{
		#' t1$plot_cor()
		#' }
		plot_cor = function(
			color_vector = c("#053061", "white", "#A50026"),
			color_palette = NULL,
			filter_feature = NULL,
			filter_env = NULL,
			keep_full_name = FALSE,
			keep_prefix = TRUE,
			text_y_order = NULL,
			text_x_order = NULL,
			xtext_angle = 30,
			xtext_size = 10,
			xtext_color = "black",
			ytext_italic = FALSE,
			ytext_size = NULL,
			ytext_color = "black",
			ytext_position = "right",
			sig_label_size = 4,
			font_family = NULL,
			legend_title = NULL,
			cluster_ggplot = "none",
			cluster_height_rows = 0.2,
			cluster_height_cols = 0.2,
			na.value = "grey50",
			trans = "identity",
			ylab_type_italic = deprecated(),
			text_y_position = deprecated(),
			...
			){
			if(lifecycle::is_present(ylab_type_italic)) {
				lifecycle::deprecate_warn("1.12.1", "plot_cor(ylab_type_italic)", "plot_cor(ytext_italic)")
				ytext_italic <- ylab_type_italic
			}
			if(lifecycle::is_present(text_y_position)) {
				lifecycle::deprecate_warn("1.12.1", "plot_cor(text_y_position)", "plot_cor(ytext_position)")
				ytext_position <- text_y_position
			}
			
			if(is.null(self$res_cor)){
				message("The res_cor is not found! It is necessary for the visualization! Call the cal_cor function automatically with default settings ... ")
				self$cal_cor()
			}
			cluster_ggplot <- match.arg(cluster_ggplot, c("none", "row", "col", "both"))
			use_data <- self$res_cor
			# self$cal_cor_method can be NULL when res_cor is assigned manually or loaded from an old object
			if(identical(self$cal_cor_method, "maaslin")){
				message("Show the coef values of Maaslin method in the heatmap ...")
				cell_value <- "coef"
				message("Use name column of object$res_cor as the variables ...")
				xvalue <- "name"
			}else{
				cell_value <- "Correlation"
				xvalue <- "Env"
			}
			if(! cell_value %in% colnames(use_data)){
				stop(cell_value, " is not found in the columns of object$res_cor! Please check the data!")
			}
			if(! xvalue %in% colnames(use_data)){
				stop(xvalue, " is not found in the columns of object$res_cor! Please check the data!")
			}
			if(!is.null(filter_feature)){
				use_feature <- lapply(as.character(unique(use_data$Taxa)), function(x){
					tmp <- use_data %>% .[.$Taxa == x, "Significance"] %>% {all(. %in% filter_feature)}
					if(tmp == FALSE){ x }
				}) %>% unlist
				use_data %<>% .[.$Taxa %in% use_feature, ]
			}
			if(!is.null(filter_env)){
				use_envvars <- lapply(as.character(unique(use_data$Env)), function(x){
					tmp <- use_data %>% .[.$Env == x, "Significance"] %>% {all(. %in% filter_env)}
					if(tmp == FALSE){ x }
				}) %>% unlist
				use_data %<>% .[.$Env %in% use_envvars, ]
			}
			if(keep_full_name == FALSE){
				if(any(grepl("\\..__", use_data$Taxa))){
					# solve maaslin |
					use_data$Taxa %<>% gsub(".*(.__.*?$)", "\\1", .)
				}else{
					# actually | may be more general as some data does not have __
					if(any(grepl("\\|", use_data$Taxa))){
						use_data$Taxa %<>% gsub(".*\\|", "", .)
					}
				}
			}
			if(keep_prefix == FALSE){
				if(any(grepl("__", use_data$Taxa))){
					use_data$Taxa %<>% gsub(".*__", "", .)
				}
			}
			
			lim_x <- NULL
			lim_y <- NULL
			
			if(length(unique(use_data$by_group)) == 1){
				clu_data <- reshape2::dcast(use_data, formula = reformulate(xvalue, "Taxa"), value.var = cell_value) %>% 
					`row.names<-`(.[,1]) %>% 
					.[, -1, drop = FALSE]
				clu_data[is.na(clu_data)] <- 0
				sig_data <- reshape2::dcast(use_data, formula = reformulate(xvalue, "Taxa"), value.var = "Significance") %>% 
					`row.names<-`(.[,1]) %>% 
					.[, -1, drop = FALSE]
				sig_data[is.na(sig_data)] <- ""

				if(ncol(clu_data) != 1){
					col_cluster <- hclust(dist(t(clu_data)))
					lim_x <- col_cluster %>% {.$labels[.$order]}
				}
				if(nrow(clu_data) != 1){
					row_cluster <- hclust(dist(clu_data))
					lim_y <- row_cluster %>% {.$labels[.$order]}
				}
			}
			if(is.factor(use_data[, xvalue]) | !is.null(text_x_order)){
				if(cluster_ggplot == "col"){
					cluster_ggplot <- "none"
					message("Change cluster_ggplot to 'none', as customized x-axis text order is provided!")
				}
				if(cluster_ggplot == "both"){
					cluster_ggplot <- "row"
					message("Change cluster_ggplot to 'row', as customized x-axis text order is provided!")
				}
				if(is.factor(use_data[, xvalue])){
					lim_x <- levels(use_data[, xvalue])
				}
				if(!is.null(text_x_order)){
					lim_x <- text_x_order
				}
			}
			if(is.factor(use_data[, "Taxa"]) | !is.null(text_y_order)){
				if(cluster_ggplot == "row"){
					cluster_ggplot <- "none"
					message("Change cluster_ggplot to 'none', as customized y-axis text order is provided!")
				}
				if(cluster_ggplot == "both"){
					cluster_ggplot <- "col"
					message("Change cluster_ggplot to 'col', as customized y-axis text order is provided!")
				}
				if(is.factor(use_data[, "Taxa"])){
					lim_y <- levels(use_data[, "Taxa"])
				}
				if(!is.null(text_y_order)){
					lim_y <- text_y_order
				}
			}
			
			p <- ggplot(aes_meco(x = xvalue, y = "Taxa", fill = cell_value), data = use_data) +
				theme_bw() + 
				geom_tile(...)
			
			if(is.null(color_palette)){
				# color_vector is only used when color_palette is not provided
				if(length(color_vector) != 3){
					stop("color_vector parameter must have three values!")
				}
				p <- p + scale_fill_gradient2(low = color_vector[1], high = color_vector[3], mid = color_vector[2], na.value = na.value, trans = trans)
			}else{
				p <- p + scale_fill_gradientn(colours = color_palette, na.value = na.value, trans = trans)
			}
			
			if(is.null(legend_title)){
				if(identical(self$cal_cor_method, "maaslin")){
					legend_fill <- "maaslin\ncoef"
				}else{
					if(is.null(self$cal_cor_method)){
						legend_fill <- "Correlation"
					}else{
						legend_fill <- paste0(toupper(substring(self$cal_cor_method, 1, 1)), substring(self$cal_cor_method, 2))
					}
				}
			}else{
				legend_fill <- legend_title
			}
			
			p <- p + geom_text(aes(label = Significance), color = "black", size = sig_label_size) + 
				labs(y = NULL, x = "Measure", fill = legend_fill) +
				theme(strip.background = element_rect(fill = "grey85", colour = "white"), axis.title = element_blank()) +
				theme(strip.text = element_text(size = 11), panel.border = element_blank(), panel.grid = element_blank())
			
			p <- p + ggplot_xtext_anglesize(xtext_angle, xtext_size, text_color = xtext_color) +
				theme(axis.text.y = element_text(colour = ytext_color, size = ytext_size))
			
			p <- p + scale_y_discrete(limits = lim_y, position = ytext_position) + scale_x_discrete(limits = lim_x)
			
			if(ytext_italic){
				p <- p + theme(axis.text.y = element_text(face = 'italic'))
			}
			if(!is.null(font_family)){
				p <- p + theme(text = element_text(family = font_family))
			}
			
			if(length(unique(use_data$by_group)) == 1){
				# when the row or column number is 1, the corresponding clustering object does not exist;
				# downgrade cluster_ggplot here to avoid the missing object error (e.g., 'row_cluster' not found)
				row_ok <- exists("row_cluster", inherits = FALSE)
				col_ok <- exists("col_cluster", inherits = FALSE)
				old_cluster <- cluster_ggplot
				if(cluster_ggplot == "row" && !row_ok){
					cluster_ggplot <- "none"
				}
				if(cluster_ggplot == "col" && !col_ok){
					cluster_ggplot <- "none"
				}
				if(cluster_ggplot == "both"){
					if(row_ok && col_ok){
						cluster_ggplot <- "both"
					}else if(row_ok){
						cluster_ggplot <- "row"
					}else if(col_ok){
						cluster_ggplot <- "col"
					}else{
						cluster_ggplot <- "none"
					}
				}
				if(old_cluster != cluster_ggplot){
					msg_txt <- if(!row_ok && !col_ok){
						"only one feature and one environmental variable are available"
					}else if(!row_ok){
						"only one feature is available for the row clustering"
					}else{
						"only one environmental variable is available for the column clustering"
					}
					message("Change cluster_ggplot from '", old_cluster, "' to '", cluster_ggplot, "', as ", msg_txt, " ...")
				}
				if(cluster_ggplot != "none"){
					if(!requireNamespace("ggtree", quietly = TRUE)){
						stop("Please first install ggtree with the command: install.packages('ggtree') !")
					}
					if(!requireNamespace("aplot", quietly = TRUE)){
						stop("Please first install aplot with the command: install.packages('aplot') !")
					}
					if(cluster_ggplot %in% c("row", "both")){
						row_plot <- ggtree::ggtree(row_cluster, hang = 0)
						p %<>% aplot::insert_left(row_plot, width = cluster_height_rows)
					}
					if(cluster_ggplot %in% c("col", "both")){
						col_plot <- ggtree::ggtree(col_cluster, hang = 0) + ggtree::layout_dendrogram()							
						p %<>% aplot::insert_top(col_plot, height = cluster_height_cols)
					}
				}
			}else{
				p <- p + facet_grid(. ~ by_group, drop = TRUE, scale = "free", space = "free_x")
			}
			p
		},
		#' @description
		#' 	Scatter plot with fitted line based on the correlation or regression.\cr
		#' 	The most important thing is to make sure that the input x and y
		#'  have correponding sample orders. If one of x and y is a matrix, the other will be also transformed to matrix with Euclidean distance.
		#'  Then, both of them are transformed to be vectors. If x or y is a vector with a single value, x or y will be
		#'  assigned according to the column selection of the \code{data_env} in the object.
		#'
		#' @param x default NULL; a single numeric or character value, a vector, or a distance matrix used for the x axis.
		#'     If x is a single value, it will be used to select the column of \code{data_env} in the object.
		#'     If x is a distance matrix, it will be transformed to be a vector.
		#' @param y default NULL; a single numeric or character value, a vector, or a distance matrix used for the y axis.
		#'     If y is a single value, it will be used to select the column of \code{data_env} in the object.
		#'     If y is a distance matrix, it will be transformed to be a vector.
		#' @param group default NULL; a character vector; if length is 1, must be a colname of \code{sample_table} in the input dataset;
		#'    Otherwise, group should be a vector having same length with x/y (for vector) or column number of x/y (for matrix).
		#' @param group_order default NULL; a vector used to order groups, i.e. reorder the legend and colors in plot when group is not NULL; 
		#' 	  If group_order is NULL and group is provided, the function can first check whether the group column of \code{sample_table} is factor. 
		#' 	  If group_order is provided, disable the group orders or factor levels in the \code{group} column of \code{sample_table}.
		#' @param color_values default \code{RColorBrewer::brewer.pal}(8, "Dark2"); color pallete for different groups.
		#' @param shape_values default NULL; a numeric vector for point shape types of groups when group is not NULL, see ggplot2 tutorial.
		#' @param type default c("cor", "lm")[1]; "cor": correlation; "lm" for regression.
		#' @param cor_method default "pearson"; one of "pearson", "kendall" and "spearman"; correlation method.
		#' @param label_sep default ";"; the separator string between different label parts.
		#' @param label.x.npc default "left"; can be numeric or character vector of the same length as the number of groups and/or panels. If too short, they will be recycled.
		#' \describe{
		#'   \item{numeric}{value should be between 0 and 1. Coordinates to be used for positioning the label, expressed in "normalized parent coordinates"}
		#'   \item{character}{allowed values include: i) one of c('right', 'left', 'center', 'centre', 'middle') for x-axis; ii) and one of 
		#'      c( 'bottom', 'top', 'center', 'centre', 'middle') for y-axis.}
		#' }
		#' @param label.y.npc default "top"; same usage with label.x.npc; also see \code{label.y.npc} parameter of \code{ggpubr::stat_cor} function.
		#' @param label.x default NULL; x axis absolute position for adding the statistic label.
		#' @param label.y default NULL; x axis absolute position for adding the statistic label.
		#' @param x_axis_title default ""; the title of x axis.
		#' @param y_axis_title default ""; the title of y axis.
		#' @param point_size default 5; point size value.
		#' @param point_alpha default 0.6; alpha value for the point color transparency.
		#' @param line_size default 0.8; line size value.
		#' @param line_color default "black"; fitted line color; only available when \code{group = NULL}.
		#' @param line_se default TRUE; Whether show the confidence interval for the fitting.
		#' @param line_se_color default "grey70"; the color to fill the confidence interval when \code{line_se = TRUE}.
		#' @param line_alpha default 0.5; alpha value for the color transparency of line confidence interval.
		#' @param pvalue_trim default 4; trim the decimal places of p value.
		#' @param cor_coef_trim default 3; trim the decimal places of correlation coefficient.
		#' @param lm_equation default TRUE; whether include the equation in the label when \code{type = "lm"}.
		#' @param lm_fir_trim default 2; trim the decimal places of first coefficient in regression.
		#' @param lm_sec_trim default 2; trim the decimal places of second coefficient in regression.
		#' @param lm_squ_trim default 2; trim the decimal places of R square in regression.
		#' @param ... other arguments passed to \code{geom_text} or \code{geom_label}.
		#' @return ggplot.
		#' @examples
		#' \donttest{
		#' t1$plot_scatterfit(x = 1, y = 2, type = "cor")
		#' t1$plot_scatterfit(x = 1, y = 2, type = "lm", point_alpha = .3)
		#' t1$plot_scatterfit(x = "pH", y = "TOC", type = "lm", group = "Group", line_se = FALSE)
		#' t1$plot_scatterfit(x = 
		#' 	 dataset$beta_diversity$bray[rownames(t1$data_env), rownames(t1$data_env)], y = "pH")
		#' }
		plot_scatterfit = function(
			x = NULL, 
			y = NULL, 
			group = NULL,
			group_order = NULL,
			color_values = RColorBrewer::brewer.pal(8, "Dark2"),
			shape_values = NULL,
			type = c("cor", "lm")[1],
			cor_method = "pearson",
			label_sep = ";",
			label.x.npc = "left", 
			label.y.npc = "top",
			label.x = NULL, 
			label.y = NULL, 
			x_axis_title = "", 
			y_axis_title = "",
			point_size = 5,
			point_alpha = 0.6,
			line_size = 0.8,
			line_color = "black",
			line_se = TRUE,
			line_se_color = "grey70",
			line_alpha = 0.5,
			pvalue_trim = 4, 
			cor_coef_trim = 3,
			lm_equation = TRUE,
			lm_fir_trim = 2,
			lm_sec_trim = 2,
			lm_squ_trim = 2,
			...
			){
			private$check_scatterfit_input(x, "x")
			private$check_scatterfit_input(y, "y")

			type <- match.arg(type, c("cor", "lm"))

			if(length(x) == 1){
				x <- self$data_env[, x]
			}
			if(length(y) == 1){
				y <- self$data_env[, y]
			}
			# first get the raw data length according to x
			x_raw_length <- ifelse(is.vector(x), length(x), ncol(x))
			if(is.null(group)){
				group_vector <- rep("all", x_raw_length)
			}else{
				if(length(group) == 1){
					if(is.null(self$dataset)){
						stop("No dataset$sample_table found! Please check the dataset input when creading the object!")
					}
					if(! group %in% colnames(self$dataset$sample_table)){
						stop("The group must be one of colnames of dataset$sample_table!")
					}
					# the sample_table names have been same with data_env when creading the object
					group_vector <- self$dataset$sample_table[, group] %>% as.character
				}else{
					group_vector <- group
				}
			}
			if(length(group_vector) != x_raw_length){
				stop("The group length is not same with x length! Please check the input data!")
			}
			if(is.vector(x) & is.vector(y)){
				if(length(x) != length(y)){
					stop("x length is not equal to y length!")
				}
				use_data <- data.frame(x = x, y = y, Group = group_vector)
			}
			# transform matrix to vector
			if(is.matrix(x) | is.matrix(y)){
				if(is.vector(x)){
					tmp <- as.data.frame(as.numeric(as.character(x)))
					x <- as.matrix(vegdist(tmp, "euclidean"))
				}
				# has make sure x is a matrix
				x <- lapply(unique(group_vector), function(i){
						data.frame("x" = as.vector(as.dist(x[group_vector == i, group_vector == i])), "Group" = i)
					}) %>% 
					do.call(rbind, .)
				if(is.vector(y)){
					tmp <- as.data.frame(as.numeric(as.character(y)))
					y <- as.matrix(vegdist(tmp, "euclidean"))
				}
				y <- lapply(unique(group_vector), function(i){
						data.frame("y" = as.vector(as.dist(y[group_vector == i, group_vector == i])), "Group" = i)
					}) %>% 
					do.call(rbind, .)
				if(nrow(x) != nrow(y)){
					stop("Converted x length is not equal to y length! Please check the input vector or matrix !")
				}else{
					use_data <- data.frame(x = x[, "x"], y = y[, "y"], Group = x[, "Group"])
				}
			}
			if(!is.null(group_order)){
				if(!all(unique(as.character(use_data$Group)) %in% group_order)){
					stop("Please check the group_order input! Part of group(s) not found in group_order!")
				}
			}
			if(!is.null(group)){
				if(length(group) == 1){
					if(is.null(group_order)){
						if(is.factor(self$dataset$sample_table[, group])){
							use_data$Group %<>% factor(., levels = levels(self$dataset$sample_table[, group]))
						}else{
							use_data$Group %<>% as.character %>% as.factor
						}
					}else{
						use_data$Group %<>% factor(., levels = group_order)
					}
				}else{
					if(is.null(group_order)){
						use_data$Group %<>% as.character %>% as.factor
					}else{
						use_data$Group %<>% factor(., levels = group_order)
					}
				}
			}
			if(!is.null(shape_values)){
				plot_shape <- "Group"
			}else{
				plot_shape <- NULL
			}
			if(is.null(group)){
				p <- ggplot(use_data, aes_meco(x = "x", y = "y"))
			}else{
				p <- ggplot(use_data, aes_meco(x = "x", y = "y", colour = "Group", shape = plot_shape))
			}
			p <- p + geom_point(size = point_size, alpha = point_alpha)
			if(is.null(group)){
				p <- p + geom_smooth(method = "lm", linewidth = line_size, color = line_color, alpha = line_alpha, se = line_se, fill = line_se_color)
			}else{
				p <- p + geom_smooth(method = "lm", linewidth = line_size, alpha = line_alpha, se = line_se, fill = line_se_color)
			}
			p <- p + stat_corlm(
				type = type, 
				cor_method = cor_method, 
				label_sep = label_sep, 
				pvalue_trim = pvalue_trim,
				cor_coef_trim = cor_coef_trim,
				lm_equation = lm_equation,
				lm_fir_trim = lm_fir_trim, 
				lm_sec_trim = lm_sec_trim,
				lm_squ_trim = lm_squ_trim,
				label.x.npc = label.x.npc, 
				label.y.npc = label.y.npc, 
				label.x = label.x, 
				label.y = label.y,
				...
				)
			p <- p + xlab(x_axis_title) + ylab(y_axis_title)
			if(!is.null(group)){
				p <- p + scale_color_manual(values = color_values)
				if(!is.null(shape_values)){
					p <- p + scale_shape_manual(values = shape_values)
				}
			}
			p
		},
		#' @description
		#' Print the trans_env object.
		print = function(){
			cat("trans_env object:\n")
			if(!is.null(self$data_env)){
				cat(paste0("Env table have ", ncol(self$data_env), " variables: ", paste0(colnames(self$data_env), collapse = ","), "\n"))
			}else{
				cat("No environmental variable table stored in the object.\n")
			}
			# summarize the analysis results available in the object
			res_summary <- c(
				"Differential test (res_diff)" = !is.null(self$res_diff),
				"Variation partitioning (res_vpa)" = !is.null(self$res_vpa),
				"Mantel test (res_mantel)" = !is.null(self$res_mantel),
				"Correlation (res_cor)" = !is.null(self$res_cor),
				"Ordination (res_ordination)" = !is.null(self$res_ordination),
				"Transformed ordination (res_ordination_trans)" = !is.null(self$res_ordination_trans)
				)
			exist_res <- names(res_summary)[res_summary]
			if(length(exist_res) == 0){
				cat("No analysis result stored in the object.\n")
			}else{
				cat("Results available: ", paste0(exist_res, collapse = "; "), "\n")
			}
			invisible(self)
		}
	),
	private = list(
		check_numeric = function(input_table){
			check_cols <- !vapply(input_table, is.numeric, logical(1))
			if(any(check_cols)){
				message("Find non-numeric columns in the object$data_env: ", paste0(colnames(input_table)[check_cols], collapse = " "), " ...")
				message("Remove non-numeric columns ...")
				if(all(check_cols)){
					stop("No variables remained after filtering! Please check the input data when creating the object!")
				}
				input_table <- input_table[, !check_cols, drop = FALSE]
			}
			input_table
		},
		stand_fun = function(arr, ref, min_perc = NULL, max_perc = NULL) {
			# arr and ref must be a two columns data.frame or matrix
			if(is.null(min_perc)){
				min_perc <- 0.1
			}
			if(is.null(max_perc)){
				max_perc <- 0.7
			}
			ref_dis <- ref[, 1]^2 + ref[, 2]^2
			max_ref_dis <- max(ref_dis)
			a <- max_ref_dis * min_perc
			b <- max_ref_dis * max_perc
			arr_dis <- arr[, 1]^2 + arr[, 2]^2
			maxdis <- max(arr_dis)
			mindis <- min(arr_dis)
			if(abs(maxdis - mindis) < .Machine$double.eps^0.5){
				# all the arrows have the same length (including the case of only one arrow), so the scaling 
				# coefficient can not be calculated; use the maximum distance directly to avoid the zero division
				norDis <- rep(b, length(arr_dis))
			}else{
				k <- (b-a)/(maxdis - mindis) 
				norDis <- a + k * (arr_dis - mindis)
			}
			per <- abs(arr[, 1]/arr[, 2])
			if(any(!is.finite(per))){
				# some arrows are located exactly on the axes, so the ratio of x to y is not finite;
				# use the polar coordinate transformation instead, which is equivalent but numerically safe
				theta <- atan2(arr[, 2], arr[, 1])
				newx <- sqrt(norDis) * cos(theta)
				newy <- sqrt(norDis) * sin(theta)
			}else{
				newx <- (((norDis*per^2) / (per^2 + 1)) ^ (1/2)) * sapply(arr[, 1], function(y) ifelse(y > 0, 1, -1))
				newy <- (abs(newx)/per) * sapply(arr[, 2], function(y) ifelse(y > 0, 1, -1))
			}
			res <- data.frame(newx, newy)
			colnames(res) <- colnames(arr)
			res
		},
		mantel_test = function(env, veg, partial_mantel, method, p_adjust_method, by_group, ...){
			variable_name <- c()
			corr_res <- c()
			p_res <- c()
			# with Scaling and Centering normalization
			for(i in 1:ncol(env)){
				if(length(unique(env[, i])) == 1){
					next
				}
				env_dist <- vegdist(scale(env[, i, drop = FALSE]), "euclid")
				if(partial_mantel == TRUE){
					zdis <- vegdist(scale(env[, -i, drop = FALSE]), "euclid")
					man1 <- mantel.partial(veg, env_dist, zdis, method = method, ...)
				}else{
					man1 <- mantel(veg, env_dist, method = method, ...)
				}
				variable_name <- c(variable_name, colnames(env)[i])
				corr_res <- c(corr_res, man1$statistic)
				p_res <- c(p_res, man1$signif)
			}
			if(partial_mantel == TRUE){
				mantel_type <- rep("partial mantel test", length(p_res))
			}else{
				mantel_type <- rep("mantel test", length(p_res))
			}
			# no valid variable is available when all the environmental variables have only one unique value
			if(length(variable_name) == 0){
				stop("No valid environmental variable for the mantel test! All the environmental variables have only one unique value. Please check the input data !")
			}
			cor_method <- rep(method, length(p_res))
			p_adjusted <- p.adjust(p_res, method = p_adjust_method)
			significance <- generate_p_siglabel(p_adjusted)
			if(is.null(by_group)){
				by_group <- "All"
			}
			res_mantel <- data.frame(by_group, variable_name, mantel_type, cor_method, corr_res, p_res, p_adjusted, significance)
			colnames(res_mantel) <- c("by_group", "Variables", "mantel type", "Correlation method", "Correlation coefficient", "p.value", "p.adjusted", "Significance")
			res_mantel
		},
		vpa_fractions = function(res_vpa, group_names){
			# parse the rownames of the hierarchical partition table to obtain the letter-group mapping
			# e.g. "[a+d+f+g] = X1" means the fractions a, d, f and g belong to the first group of variables
			fract_names <- rownames(res_vpa$part$fract)
			single_rows <- fract_names[grepl("= X[0-9]+$", fract_names)]
			if(length(single_rows) != length(group_names)){
				stop("Failed to parse the result of vegan::varpart! Please report this to the maintainer!")
			}
			letter2group <- list()
			for(i in single_rows){
				split_res <- strsplit(i, " = ", fixed = TRUE)[[1]]
				# the fraction letters are joint with "+" for 2 or 3 groups, but not for 4 groups in vegan
				letters_i <- gsub("\\[|\\]|\\+", "", split_res[1])
				group_i <- as.integer(gsub("X", "", split_res[2], fixed = TRUE))
				for(j in strsplit(letters_i, "")[[1]]){
					letter2group[[j]] <- c(letter2group[[j]], group_i)
				}
			}
			ind_table <- res_vpa$part$indfract
			res_frac <- c()
			residual_value <- NULL
			for(i in seq_len(nrow(ind_table))){
				use_rowname <- rownames(ind_table)[i]
				if(grepl("Residuals", use_rowname)){
					residual_value <- ind_table$Adj.R.square[i]
					next
				}
				use_letter <- gsub("^\\[([a-z]+)\\].*$", "\\1", use_rowname)
				if(! use_letter %in% names(letter2group)){
					stop("Failed to parse the result of vegan::varpart! Please report this to the maintainer!")
				}
				use_groups <- sort(letter2group[[use_letter]])
				use_name <- paste0(group_names[use_groups], collapse = "&")
				res_frac[use_name] <- ind_table$Adj.R.square[i]
			}
			if(length(res_frac) != 2^length(group_names) - 1){
				stop("Failed to parse the result of vegan::varpart! Please report this to the maintainer!")
			}
			list(frac = res_frac, residual = residual_value)
		},
		check_scatterfit_input = function(input, char_name){
			if(!(is.vector(input) | is.matrix(input))){
				stop("The input ", char_name, " is neither a vector nor a matrix !")
			}
		}
	),
	lock_class = FALSE,
	lock_objects = FALSE
)
