#----------------------------------------------------------------------
# genome_spans is a track type for creating many plot types from standarized BED format span files
# files do not need to actually be named ".bed", but they will functionally be BED if they can be read by this track type
# expects one or more input bed[.bgz] files, i.e., with at least columns (in this order):
#   chrom
#   start (0-indexed)
#   end   (1-indexed)
# plus variable additional columns name, score and strand, as per parseTabixBedFormat(),
# silent errors are thrown if a column required for a plot type is not found in the data.table
#----------------------------------------------------------------------
# genome_spans is not a complete track class, it is used by calling function from your track class
#----------------------------------------------------------------------

# support for span packing
getPackedSpans <- function(track, coord, spansFamily, itemsList, itemData) {
    Pack_Padding_Fraction <- getTrackSetting(track, spansFamily, "Pack_Padding_Fraction", 0.025)
    padding <- coord$width * Pack_Padding_Fraction
    n <- nrow(itemData)
    if (n == 0L) {
        itemsList$ymin <- 0.5
        itemsList$ymax <- 0.5
        return(list(itemsList = itemsList, itemData = itemData))
    }
    if (is.unsorted(itemData$x1)) data.table::setorder(itemData, x1, x2)
    x1 <- itemData$x1
    x2 <- itemData$x2
    y <- integer(n)
    ends <- rep(-Inf, n)
    n_lanes <- 0L
    for (i in seq_len(n)) {
        start_pos <- x1[i] - padding
        placed <- FALSE
        # Find the first available lane (lowest y) and stop immediately
        for (j in seq_len(n_lanes)) {
            if (start_pos >= ends[j]) {
                y[i] <- j
                ends[j] <- x2[i]
                placed <- TRUE
                break
            }
        }
        # If no existing lane fits, open a new one
        if (!placed) {
            n_lanes <- n_lanes + 1L
            y[i] <- n_lanes
            ends[n_lanes] <- x2[i]
        }
    }
    itemData[, y := ..y]
    itemsList$ymin <- 0.5
    itemsList$ymax <- n_lanes + 0.5
    list(
        itemsList = itemsList,
        itemData = itemData
    )
}
getUnpackedSpans <- function(itemsList, itemData){
    itemData[, y := 1:.N]
    itemsList$ymin <- 0.5
    itemsList$ymax <- nrow(itemData) + 0.5  
    list(
        itemsList = itemsList,
        itemData = itemData
    )
}

# track build function
build.genome_spans_track <- function(track, reference, coord, layout, dataFn, trackBuffer = NULL,
                                     spansFamily = "Spans", scoresFamily = "Scores", yAxisFamily = "Y_Axis",
                                     scoreLabel = NULL, overplotSpansFn = NULL, defaultItems = NULL,
                                     legendNames = NULL, inchesPerRow = NULL){ # function(track)

    # collect all individual bed tracks
    itemsList <- getItemsData(track, reference, coord, dataFn, parseXY = FALSE, defaultItems = defaultItems)
    if(!itemsList$hasData) return(trackInfo(track, coord, layout, "no spans in region"))
    itemNames <- sub(".bed.bgz", "", sapply(names(itemsList$d), basename))
    nItems <- length(itemNames)
    
    # parse the data into XY coordinates base on requested plot type
    Plot_Spans_As <- trimws(getTrackSetting(track, spansFamily, "Plot_Spans_As", "scores"))
    Stranded <- getTrackSetting(track, spansFamily, "Stranded", TRUE)
    nullStrand <- if(Stranded) "+" else "."
    # score plot types
    if(Plot_Spans_As == "heat_map"){
        Heat_Map_Bins <- getTrackSetting(track, spansFamily, "Heat_Map_Bins", 100) 
        Heat_Map_Max  <- getTrackSetting(track, spansFamily, "Heat_Map_Max", 0) 
        plotBinSize <- round(coord$width / Heat_Map_Bins, 0)
        itemsList$d <- lapply(itemsList$d, function(dt){
            if(!("score" %in% names(dt))) return(NA) else {
                if(!("strand" %in% names(dt))) dt[, strand := nullStrand]
                dt[, start := start + 1]
                bins <- expandTabixBinRuns(dt, binSize = 1, stranded = Stranded, na.value = 0, minusStrandNeg = FALSE) %>%
                        aggregateTabixBins(track, coord, plotBinSize, aggFn = mean, 
                                           asFractionOfMax = TRUE, maxY = Heat_Map_Max, limitToOne = TRUE)
                bins[, .(
                    strand = strand,
                    x1 = x,
                    x2 = x + plotBinSize - 1,
                    alpha = y
                )]
            }
        })
        missingScores <- is.na(itemsList$d)
        if(any(missingScores)) {
            return(trackInfo(track, coord, layout, paste("no score column:", paste(itemNames[missingScores], collapse = ", ")), isError = TRUE))
        }
        if(!is.null(trackBuffer)) trackBuffer[[track$id]] <- itemsList$d
        buildHeatMapTrackImage(
            track, coord, layout,
            itemsList, itemNames,
            stranded = Stranded, ylab = NULL,
            dataFamily = spansFamily
        )  

    } else if(Plot_Spans_As == "scores"){
        Score_Position <- getTrackSetting(track, spansFamily, "Score_Position", "center") 
        itemsList$d <- lapply(itemsList$d, function(dt){
            if(!("score" %in% names(dt))) return(NA) else {
                x <- data.table(
                    strand = if("strand" %in% names(dt)) dt$strand else nullStrand,
                    x = switch(
                        Score_Position,
                        start   = dt$start + 1,
                        center  = dt$start + 1 + (dt$end - dt$start - 1) / 2,
                        end     = dt$end
                    ),
                    y = dt$score
                )    
                itemsList$ymin <<- min(itemsList$ymin, x$y, na.rm = TRUE)
                itemsList$ymax <<- max(itemsList$ymax, x$y, na.rm = TRUE)    
                x 
            }
        })
        missingScores <- is.na(itemsList$d)
        if(any(missingScores)) {
            return(trackInfo(track, coord, layout, paste("no score column:", paste(itemNames[missingScores], collapse = ", ")), isError = TRUE))
        }
        itemData <- mergeXYTrackItems(itemsList, itemNames)
        if(!is.null(trackBuffer)) trackBuffer[[track$id]] <- itemData
        buildXYTrackImage(
            track, reference, coord, layout,
            itemsList, itemNames, itemData,
            stranded = Stranded, allowNeg = TRUE, ylab = scoreLabel,
            dataFamily = scoresFamily, yAxisFamily = yAxisFamily
        )            

    # span plot types (including when the Y-axis is the score value)
    } else {
        # Multi_Sample <- trimws(getTrackSetting(track, spansFamily, "Multi_Sample", "admixed"))
        itemsList$hasScore <- logical()
        itemsList$d <- lapply(1:nItems, function(i){
            dt <- itemsList$d[[i]]
            hasScore <- "score" %in% names(dt)
            x <- data.table(
                source = itemNames[i],
                strand = if("strand" %in% names(dt)) dt$strand else nullStrand,
                x1 = dt$start + 1,
                x2 = dt$end,
                y = if(!hasScore) NA else dt$score
            )
            if ("col" %in% names(dt)) x[, col := dt$col]
            if(!is.null(overplotSpansFn)) x <- cbind(x, dt[, .SD, .SDcols = names(dt)[!(names(dt) %in% names(x))]])
            itemsList$ymin <<- min(itemsList$ymin, x$y, na.rm = TRUE)
            itemsList$ymax <<- max(itemsList$ymax, x$y, na.rm = TRUE)   
            itemsList$hasScore <<- c(itemsList$hasScore, hasScore)
            x 
        })
        missingScores <- !itemsList$hasScore
        if(any(missingScores) && Plot_Spans_As == "scored_spans") {
            return(trackInfo(track, coord, layout, paste("no score column:", paste(itemNames[missingScores], collapse = ", ")), isError = TRUE))
        }
        itemData <- do.call(rbind, itemsList$d)[order(x1, x2)]
        yaxt <- "s"

        if(Plot_Spans_As == "packed_spans"){
            x <- getPackedSpans(track, coord, spansFamily, itemsList, itemData)
            itemsList <- x$itemsList
            itemData <- x$itemData
            yaxt <- "n"
        } else if(Plot_Spans_As == "unpacked_spans"){
            x <- getUnpackedSpans(itemsList, itemData)
            itemsList <- x$itemsList
            itemData <- x$itemData
            yaxt <- "n"
        } # default from above is scored_spans

        if(!is.null(trackBuffer)) trackBuffer[[track$id]] <- itemData
        buildSpanTrackImage (
            track, coord, layout,
            itemsList, itemNames, itemData,
            stranded = Stranded, allowNeg = TRUE, 
            ylab = if(Plot_Spans_As == "scored_spans") scoreLabel else NULL,
            ylim = c(itemsList$ymin, itemsList$ymax), yaxt = yaxt,
            dataFamily = spansFamily, yAxisFamily = yAxisFamily, 
            hLines = Plot_Spans_As == "scored_spans",
            overplotFn = overplotSpansFn,
            legendNames = legendNames,
            inchesPerRow = inchesPerRow
        )
    }
}
