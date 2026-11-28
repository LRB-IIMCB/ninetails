################################################################################
# VISUAL INSPECTION OF SIGNALS - FAST5-BASED
################################################################################
#' Draws an entire squiggle for given read.
#'
#' Creates segmented plot of raw/rescaled ONT RNA signal (with or without moves).
#' A standalone function; does not rely on any other preprocessing, depends
#' solely on Nanopolish, Guppy and fast5 input.
#'
#' The output plot includes an entire squiggle corresponding to the given ONT
#' read. Vertical lines mark the 5' (navy blue) and 3' (red) termini of polyA
#' tail according to the Nanopolish polyA function. In order to maintain
#' readability of the graph (and to avoid plotting high cliffs - e.g. jets
#' of the signal caused by a sudden surge of current in the sensor)
#' the signal is winsorised.
#'
#' Moves may be plotted only for reads basecalled by Guppy basecaller.
#' Otherwise the function will throw an error.
#'
#' @param readname character string. Name of the given read within the
#' analyzed dataset.
#'
#' @param nanopolish character string. Full path of the .tsv file produced
#' by nanopolish polya function.
#'
#' @param sequencing_summary character string. Full path of the .txt file
#' with sequencing summary.
#'
#' @param workspace character string. Full path of the directory to search the
#' basecalled fast5 files in. The Fast5 files have to be multi-fast5 file.
#'
#' @param basecall_group character string ("Basecall_1D_000" is set
#' as a default). Name of the level in the Fast5 file hierarchy from
#' which the data should be extracted.
#'
#' @param moves logical [TRUE/FALSE]. If TRUE, moves would be plotted in
#' the background as vertical bars/gaps (for values 0/1, respectively)
#' and the signal (squiggle) would be plotted in the foreground.
#' Otherwise, only the signal would be plotted. As a default,
#' "FALSE" value is set.
#'
#' @param rescale logical [TRUE/FALSE]. If TRUE, the signal will be rescaled for
#' picoamps (pA) per second (s). If FALSE, raw signal per position will be
#' plotted. As a default, the "FALSE" value is set.
#'
#' @return ggplot2 object with squiggle plot depicting nanopore read signal.
#' @export
#'
#' @examples
#' \dontrun{
#'
#'plot <- ninetails::plot_squiggle_fast5(
#'  readname = "0226b5df-f9e5-4774-bbee-7719676f2ceb",
#'  nanopolish = system.file('extdata',
#'                           'test_data',
#'                           'nanopolish_output.tsv',
#'                           package = 'ninetails'),
#'  sequencing_summary = system.file('extdata',
#'                                   'test_data',
#'                                   'sequencing_summary.txt',
#'                                   package = 'ninetails'),
#'  workspace = system.file('extdata',
#'                          'test_data',
#'                          'basecalled_fast5',
#'                          package = 'ninetails'),
#'  basecall_group = 'Basecall_1D_000',
#'  moves = FALSE,
#'  rescale = TRUE)
#'
#' print(plot)
#'
#'}
#

plot_squiggle_fast5 <- function(readname,
                                nanopolish,
                                sequencing_summary,
                                workspace,
                                basecall_group = "Basecall_1D_000",
                                moves = FALSE,
                                rescale = FALSE) {

  #Assertions
  if (missing(readname)) {
    stop(
      "Readname [string] is missing. Please provide a valid readname argument.",
      call. = FALSE
    )
  }

  if (missing(workspace)) {
    stop(
      "Directory [string] with basecalled fast5s is missing. Please provide a valid workspace argument.",
      call. = FALSE
    )
  }
  if (missing(sequencing_summary)) {
    stop(
      "Sequencing summary file [string] is missing. Please provide a valid sequencing_summary argument.",
      call. = FALSE
    )
  }

  if (missing(nanopolish)) {
    stop(
      "Nanopolish polya output [string] is missing. Please provide a valid nanopolish argument.",
      call. = FALSE
    )
  }

  if (is_string(nanopolish)) {
    # if string provided as an argument, read from file
    # handle nanopolish
    assert_file_exists(nanopolish)
    nanopolish <- vroom::vroom(
      nanopolish,
      col_select = c(
        readname,
        polya_start,
        transcript_start,
        adapter_start,
        leader_start
      ),
      show_col_types = FALSE
    )
    colnames(nanopolish)[1] <- "read_id" #because there was conflict with the same vars
  }

  #else: make sure that nanopolish is an  object with rows
  if (!is.data.frame(nanopolish) || nrow(nanopolish) == 0) {
    stop(
      "Empty data frame provided as an input (nanopolish). Please provide valid input"
    )
  }

  nanopolish <- nanopolish[nanopolish$read_id == readname, ]
  adapter_start_position <- nanopolish$adapter_start
  leader_start_position <- nanopolish$leader_start
  polya_start_position <- nanopolish$polya_start
  transcript_start_position <- nanopolish$transcript_start
  #define polya end position
  polya_end_position <- transcript_start_position - 1

  if (is_string(sequencing_summary)) {
    #handle sequencing summary
    assert_file_exists(sequencing_summary)
    sequencing_summary <- vroom::vroom(
      sequencing_summary,
      col_select = c(filename, read_id),
      show_col_types = FALSE
    )
  }

  sequencing_summary <- sequencing_summary[
    sequencing_summary$read_id == readname,
  ]

  if (!is.data.frame(sequencing_summary) || nrow(sequencing_summary) == 0) {
    stop(
      "Empty data frame provided as an input (sequencing_summary). Please provide valid input"
    )
  }

  # Extract data from fast5 file
  fast5_file <- sequencing_summary$filename
  fast5_readname <- paste0("read_", readname) # in fast5 file structure each readname has suffix "read_"
  fast5_file_path <- file.path(workspace, fast5_file) #this is path to browsed fast5 file

  signal <- rhdf5::h5read(
    file.path(fast5_file_path),
    paste0(fast5_readname, "/Raw/Signal")
  )
  signal <- as.vector(signal) # initially signal is stored as an array, I prefer to vectorize it for further manipulations with dframes

  # retrieving sequence, traces & move tables
  BaseCalled_template <- rhdf5::h5read(
    fast5_file_path,
    paste0(fast5_readname, "/Analyses/", basecall_group, "/BaseCalled_template")
  )
  move <- BaseCalled_template$Move #how the basecaller "moves" through the called sequence, and allows for a mapping from basecall to raw data
  move <- as.numeric(move) # change data type as moves are originally stored as raw

  #read parameters stored in channel_id group
  channel_id <- rhdf5::h5readAttributes(
    fast5_file_path,
    paste0(fast5_readname, "/channel_id")
  ) # parent dir for attributes (within fast5 file)
  digitisation <- channel_id$digitisation # number of quantisation levels in the analog to digital converter
  digitisation <- as.integer(digitisation)
  offset <- channel_id$offset # analog to digital signal error
  offset <- as.integer(offset)
  range <- channel_id$range # difference between the smallest and greatest values
  range <- as.integer(range)
  sampling_rate <- channel_id$sampling_rate # number of data points collected per second
  sampling_rate <- as.integer(sampling_rate)

  #read parameters (attrs) stored in basecall_1d_template
  basecall_1d_template <- rhdf5::h5readAttributes(
    fast5_file_path,
    paste0(
      fast5_readname,
      "/Analyses/",
      basecall_group,
      "/Summary/basecall_1d_template"
    )
  ) # parent dir for attributes (within fast5)
  stride <- basecall_1d_template$block_stride #  this parameter allows to sample data elements along a dimension
  called_events <- basecall_1d_template$called_events # number of events (nanopore translocations) recorded by device for given read

  # close all handled instances (groups, attrs) of fast5 file
  rhdf5::h5closeAll()

  #winsorize signal (remove cliffs) thanks to this, all signals are plotted without current jets
  signal_q <- stats::quantile(
    x = signal,
    probs = c(0.002, 0.998),
    na.rm = TRUE,
    type = 7
  )
  minimal_val <- signal_q[1L]
  maximal_val <- signal_q[2L]
  signal[signal < minimal_val] <- minimal_val
  signal[signal > maximal_val] <- maximal_val
  signal <- as.integer(signal)

  # number of events expanded for whole signal vec (this is estimation of signal length, however keep in mind that decimal values are ignored)
  number_of_events <- called_events * stride
  signal_length <- length(signal)

  #handling move data
  moves_sample_wise_vector <- c(
    rep(move, each = stride),
    rep(NA, signal_length - number_of_events)
  )

  #creating signal df
  signal_df <- data.frame(
    position = seq(1, signal_length, 1),
    signal = signal[1:signal_length],
    moves = moves_sample_wise_vector
  ) # this is signal converted to dframe

  # signal segmentation factor
  #adapter sequence
  signal_df$segment[signal_df$position < polya_start_position] <- "adapter"
  #transcript sequence
  signal_df$segment[
    signal_df$position >= transcript_start_position
  ] <- "transcript"
  #polya sequence
  signal_df$segment[
    signal_df$position >= polya_start_position &
      signal_df$position <= polya_end_position
  ] <- "poly(A)"
  signal_df$segment <- as.factor(signal_df$segment)

  # plotting squiggle

  if (rescale == TRUE) {
    #additional df cols need for rescaling data
    signal_df <- dplyr::mutate(signal_df, time = position / sampling_rate)
    signal_df <- dplyr::mutate(
      signal_df,
      pA = ((signal + offset) * (range / digitisation))
    )
    #plotting signal rescaled to picoamps per second
    squiggle <- ggplot2::ggplot(data = signal_df, ggplot2::aes(x = time)) +
      ggplot2::geom_line(ggplot2::aes(y = pA, color = segment)) +
      ggplot2::theme_bw() +
      ggplot2::scale_colour_manual(values = c("#089bcc", "#f56042", "#3a414d"))
    g.line <- ggplot2::geom_vline(
      xintercept = polya_start_position / sampling_rate,
      color = "#700f25"
    )
    g.line2 <- ggplot2::geom_vline(
      xintercept = polya_end_position / sampling_rate,
      color = "#0f3473"
    )
    g.labs <- ggplot2::labs(
      title = paste0("Read ", readname),
      x = "time [s]",
      y = "signal [pA]"
    )
    g.moves <- ggplot2::geom_line(ggplot2::aes(y = moves * 150), alpha = 0.3)
  } else if (rescale == FALSE) {
    #plotting raw signal
    squiggle <- ggplot2::ggplot(data = signal_df, ggplot2::aes(x = position)) +
      ggplot2::geom_line(ggplot2::aes(y = signal, color = segment)) +
      ggplot2::theme_bw() +
      ggplot2::scale_colour_manual(values = c("#089bcc", "#f56042", "#3a414d"))
    g.line <- ggplot2::geom_vline(
      xintercept = polya_start_position,
      color = "#700f25"
    )
    g.line2 <- ggplot2::geom_vline(
      xintercept = polya_end_position,
      color = "#0f3473"
    )
    g.labs <- ggplot2::labs(
      title = paste0("Read ", readname),
      x = "position",
      y = "signal [raw]"
    )
    g.moves <- ggplot2::geom_line(ggplot2::aes(y = moves * 1000), alpha = 0.3)
  }

  if (moves == TRUE) {
    plot_squiggle <- squiggle + g.line + g.line2 + g.labs + g.moves
  } else if (moves == FALSE) {
    plot_squiggle <- squiggle + g.line + g.line2 + g.labs
  }

  return(plot_squiggle)
}


#' Draws tail range squiggle for given read.
#'
#' Creates segmented plot of raw/rescaled ONT RNA signal (with or without moves).
#' A standalone function; does not rely on any other preprocessing, depends
#' solely on Nanopolish, Guppy and fast5 input.
#'
#' The output plot includes an entire tail region (orange) and +/- 150 positions
#' flanks of adapter (blue) and transcript body (black) regions. Vertical lines
#' mark the 5' (navy blue) and 3' (red) termini of polyA tail according to the
#' Nanopolish polyA function. In order to maintain readability of the graph
#' (and to avoid plotting high cliffs - e.g. jets of the signal caused
#' by a sudden surge of current in the sensor) the signal is winsorised.
#'
#' Moves may be plotted only for reads basecalled by Guppy basecaller.
#' Otherwise the function will throw an error.
#'
#' @param readname character string. Name of the given read within the
#' analyzed dataset.
#'
#' @param nanopolish character string. Full path of the .tsv file produced
#' by nanopolish polya function.
#'
#' @param sequencing_summary character string. Full path of the .txt file
#' with sequencing summary.
#'
#' @param workspace character string. Full path of the directory to search the
#' basecalled fast5 files in. The Fast5 files have to be multi-fast5 file.
#'
#' @param basecall_group character string ("Basecall_1D_000" is set
#' as a default). Name of the level in the Fast5 file hierarchy from
#' which the data should be extracted.
#'
#' @param moves logical [TRUE/FALSE]. If TRUE, moves would be plotted in
#' the background as vertical bars/gaps (for values 0/1, respectively)
#' and the signal (squiggle) would be plotted in the foreground.
#' Otherwise, only the signal would be plotted. As a default,
#' "FALSE" value is set.
#'
#' @param rescale logical [TRUE/FALSE]. If TRUE, the signal will be rescaled for
#' picoamps (pA) per second (s). If FALSE, raw signal per position will be
#' plotted. As a default, the "FALSE" value is set.
#'
#' @return ggplot2 object with squiggle plot centered on tail range.
#' @export
#'
#' @examples
#' \dontrun{
#'
#' plot <- ninetails::plot_tail_range_fast5(
#'   readname = "0226b5df-f9e5-4774-bbee-7719676f2ceb",
#'   nanopolish = system.file('extdata',
#'                            'test_data',
#'                            'nanopolish_output.tsv',
#'                            package = 'ninetails'),
#'   sequencing_summary = system.file('extdata',
#'                                    'test_data',
#'                                    'sequencing_summary.txt',
#'                                    package = 'ninetails'),
#'   workspace = system.file('extdata',
#'                           'test_data',
#'                           'basecalled_fast5',
#'                           package = 'ninetails'),
#'   basecall_group = 'Basecall_1D_000',
#'   moves = TRUE,
#'   rescale = TRUE)
#'
#' print(plot)
#'
#'}
#

plot_tail_range_fast5 <- function(readname,
                                  nanopolish,
                                  sequencing_summary,
                                  workspace,
                                  basecall_group = "Basecall_1D_000",
                                  moves = FALSE,
                                  rescale = FALSE) {

  #Assertions
  if (missing(readname)) {
    stop(
      "Readname [string] is missing. Please provide a valid readname argument.",
      call. = FALSE
    )
  }

  if (missing(workspace)) {
    stop(
      "Directory [string] with basecalled fast5s is missing. Please provide a valid workspace argument.",
      call. = FALSE
    )
  }
  if (missing(sequencing_summary)) {
    stop(
      "Sequencing summary file [string] is missing. Please provide a valid sequencing_summary argument.",
      .call = FALSE
    )
  }

  if (missing(nanopolish)) {
    stop(
      "Nanopolish polya output [string] is missing. Please provide a valid nanopolish argument.",
      .call = FALSE
    )
  }

  if (is_string(nanopolish)) {
    # if string provided as an argument, read from file
    # handle nanopolish
    assert_file_exists(nanopolish)
    nanopolish <- vroom::vroom(
      nanopolish,
      col_select = c(
        readname,
        polya_start,
        transcript_start,
        adapter_start,
        leader_start
      ),
      show_col_types = FALSE
    )
    colnames(nanopolish)[1] <- "read_id" #because there was conflict with the same vars
  }

  #else: make sure that nanopolish is an  object with rows
  if (!is.data.frame(nanopolish) || nrow(nanopolish) == 0) {
    stop(
      "Empty data frame provided as an input (nanopolish). Please provide valid input"
    )
  }

  colnames(nanopolish)[1] <- "read_id" #because there was conflict with the same vars

  nanopolish <- nanopolish[nanopolish$read_id == readname, ]
  adapter_start_position <- nanopolish$adapter_start
  leader_start_position <- nanopolish$leader_start
  polya_start_position <- nanopolish$polya_start
  transcript_start_position <- nanopolish$transcript_start
  #define polya end position
  polya_end_position <- transcript_start_position - 1

  if (is_string(sequencing_summary)) {
    #handle sequencing summary
    assert_file_exists(sequencing_summary)
    sequencing_summary <- vroom::vroom(
      sequencing_summary,
      col_select = c(filename, read_id),
      show_col_types = FALSE
    )
  }

  sequencing_summary <- sequencing_summary[
    sequencing_summary$read_id == readname,
  ]

  if (!is.data.frame(sequencing_summary) || nrow(sequencing_summary) == 0) {
    stop(
      "Empty data frame provided as an input (sequencing_summary). Please provide valid input"
    )
  }

  sequencing_summary <- sequencing_summary[
    sequencing_summary$read_id == readname,
  ]

  # Extract data from fast5 file
  fast5_file <- sequencing_summary$filename
  fast5_readname <- paste0("read_", readname) # in fast5 file structure each readname has suffix "read_"
  fast5_file_path <- file.path(workspace, fast5_file) #this is path to browsed fast5 file

  signal <- rhdf5::h5read(
    file.path(fast5_file_path),
    paste0(fast5_readname, "/Raw/Signal")
  )
  signal <- as.vector(signal) # initially signal is stored as an array, I prefer to vectorize it for further manipulations with dframes

  # retrieving sequence, traces & move tables
  BaseCalled_template <- rhdf5::h5read(
    fast5_file_path,
    paste0(fast5_readname, "/Analyses/", basecall_group, "/BaseCalled_template")
  )
  move <- BaseCalled_template$Move #how the basecaller "moves" through the called sequence, and allows for a mapping from basecall to raw data
  move <- as.numeric(move) # change data type as moves are originally stored as raw

  #read parameters stored in channel_id group
  channel_id <- rhdf5::h5readAttributes(
    fast5_file_path,
    paste0(fast5_readname, "/channel_id")
  ) # parent dir for attributes (within fast5 file)
  digitisation <- channel_id$digitisation # number of quantisation levels in the analog to digital converter
  digitisation <- as.integer(digitisation)
  offset <- channel_id$offset # analog to digital signal error
  offset <- as.integer(offset)
  range <- channel_id$range # difference between the smallest and greatest values
  range <- as.integer(range)
  sampling_rate <- channel_id$sampling_rate # number of data points collected per second
  sampling_rate <- as.integer(sampling_rate)

  #read parameters (attrs) stored in basecall_1d_template
  basecall_1d_template <- rhdf5::h5readAttributes(
    fast5_file_path,
    paste0(
      fast5_readname,
      "/Analyses/",
      basecall_group,
      "/Summary/basecall_1d_template"
    )
  ) # parent dir for attributes (within fast5)
  stride <- basecall_1d_template$block_stride #  this parameter allows to sample data elements along a dimension
  called_events <- basecall_1d_template$called_events # number of events (nanopore translocations) recorded by device for given read

  # close all handled instances (groups, attrs) of fast5 file
  rhdf5::h5closeAll()

  #winsorize signal (remove cliffs) thanks to this, all signals are plotted without current jets
  signal_q <- stats::quantile(
    x = signal,
    probs = c(0.002, 0.998),
    na.rm = TRUE,
    type = 7
  )
  minimal_val <- signal_q[1L]
  maximal_val <- signal_q[2L]
  signal[signal < minimal_val] <- minimal_val
  signal[signal > maximal_val] <- maximal_val
  signal <- as.integer(signal)

  # number of events expanded for whole signal vec (this is estimation of signal length, however keep in mind that decimal values are ignored)
  number_of_events <- called_events * stride
  signal_length <- length(signal)

  #handling move data
  moves_sample_wise_vector <- c(
    rep(move, each = stride),
    rep(NA, signal_length - number_of_events)
  )

  #creating signal df
  signal_df <- data.frame(
    position = seq(1, signal_length, 1),
    signal = signal[1:signal_length],
    moves = moves_sample_wise_vector
  ) # this is signal converted to dframe

  # signal segmentation factor
  #adapter sequence
  signal_df$segment[signal_df$position < polya_start_position] <- "adapter"
  #transcript sequence
  signal_df$segment[
    signal_df$position >= transcript_start_position
  ] <- "transcript"
  #polya sequence
  signal_df$segment[
    signal_df$position >= polya_start_position &
      signal_df$position <= polya_end_position
  ] <- "poly(A)"
  signal_df$segment <- as.factor(signal_df$segment)

  # trim tail region:
  trim_position_upstream <- polya_start_position - 150
  trim_position_downstream <- transcript_start_position + 150

  signal_df <- signal_df[trim_position_upstream:trim_position_downstream, ]

  # plotting squiggle

  if (rescale == TRUE) {
    #additional df cols need for rescaling data
    signal_df <- dplyr::mutate(signal_df, time = position / sampling_rate)
    signal_df <- dplyr::mutate(
      signal_df,
      pA = ((signal + offset) * (range / digitisation))
    )
    #plotting signal rescaled to picoamps per second
    squiggle <- ggplot2::ggplot(data = signal_df, ggplot2::aes(x = time)) +
      ggplot2::geom_line(ggplot2::aes(y = pA, color = segment)) +
      ggplot2::theme_bw() +
      ggplot2::scale_colour_manual(values = c("#089bcc", "#f56042", "#3a414d"))
    g.line <- ggplot2::geom_vline(
      xintercept = polya_start_position / sampling_rate,
      color = "#700f25"
    )
    g.line2 <- ggplot2::geom_vline(
      xintercept = polya_end_position / sampling_rate,
      color = "#0f3473"
    )
    g.labs <- ggplot2::labs(
      title = paste0("Read ", readname),
      x = "time [s]",
      y = "signal [pA]"
    )
    g.moves <- ggplot2::geom_line(ggplot2::aes(y = moves * 150), alpha = 0.3)
  } else if (rescale == FALSE) {
    #plotting raw signal
    squiggle <- ggplot2::ggplot(data = signal_df, ggplot2::aes(x = position)) +
      ggplot2::geom_line(ggplot2::aes(y = signal, color = segment)) +
      ggplot2::theme_bw() +
      ggplot2::scale_colour_manual(values = c("#089bcc", "#f56042", "#3a414d"))
    g.line <- ggplot2::geom_vline(
      xintercept = polya_start_position,
      color = "#700f25"
    )
    g.line2 <- ggplot2::geom_vline(
      xintercept = polya_end_position,
      color = "#0f3473"
    )
    g.labs <- ggplot2::labs(
      title = paste0("Read ", readname),
      x = "position",
      y = "signal [raw]"
    )
    g.moves <- ggplot2::geom_line(ggplot2::aes(y = moves * 1000), alpha = 0.3)
  }

  if (moves == TRUE) {
    plot_squiggle <- squiggle + g.line + g.line2 + g.labs + g.moves
  } else if (moves == FALSE) {
    plot_squiggle <- squiggle + g.line + g.line2 + g.labs
  }

  return(plot_squiggle)
}

################################################################################
# INDEPENDENT OF FAST5 FORMAT
################################################################################

#' Draws a portion of poly(A) tail squiggle (chunk) for given read.
#'
#' This function allows to visualise a single fragment of the poly(A) tail area
#' defined by the fragment name (chunk_name). Intended for use on the output of
#' create_tail_chunk_list_moved function.
#'
#' Currently, draws only the raw signal, without the option to scale
#' to picoamperes [pA].
#'
#' @param chunk_name character string. Name of the given read segment (chunk)
#' within the given tail_chunk_list object.
#'
#' @param tail_chunk_list character string. The list object produced
#' by create_chunk_list function.
#'
#' @return ggplot2 object with squiggle plot depicting given fragment of
#' analyzed poly(A) tail.
#'
#' @export
#'
#' @examples
#'\dontrun{
#'
#'example <- ninetails::plot_tail_chunk(
#'  chunk_name = "5c2386e6-32e9-4e15-a5c7-2831f4750b2b_1",
#'  tail_chunk_list = tcl)
#'
#' print(example)
#'
#'}

plot_tail_chunk <- function(chunk_name, tail_chunk_list) {
  #assertions
  if (missing(tail_chunk_list)) {
    stop(
      "List of tail chunks is missing. Please provide a valid tail_chunk_list argument.",
      call. = FALSE
    )
  }

  if (missing(chunk_name)) {
    stop(
      "Chunk_name is missing. Please provide a valid chunk_name argument.",
      call. = FALSE
    )
  }

  assert_condition(
    is.list(tail_chunk_list),
    paste(
      "Given tail_chunk_list object is not a list. Please provide a valid argument."
    )
  )

  #TODO
  #add assertion checking whether given chunk is present in the tail chunk list or not

  #retrieve actual signal name from chiunk_name
  signal_name <- gsub("\\_.*", "", chunk_name)

  #retrieve the signal values from tail_chunk_list
  signal <- tail_chunk_list[[signal_name]][[chunk_name]][[1]]

  #create signal dataframe for plotting
  signal_df <- data.frame(
    position = seq(1, length(signal), 1),
    signal = signal[1:length(signal)]
  )

  #plot
  plot_squiggle <- ggplot2::ggplot(
    data = signal_df,
    ggplot2::aes(x = position)
  ) +
    ggplot2::geom_line(ggplot2::aes(y = signal), color = "#3271a8") +
    ggplot2::theme_bw() +
    ggplot2::labs(title = paste0("Read ", chunk_name))

  return(plot_squiggle)
}

################################################################################
# VISUAL REPRESENTATION OF GAFS
################################################################################

#' Creates a visual representation of gramian angular field corresponding to the
#' given poly(A) tail fragment (chunk).
#'
#' The function uses a rainbow palette from grDevices, which makes the matrix
#' more visually pleasing than greyscale (however this is just a visual sugar
#' for human user, as the computer "sees" the data in greyscale
#' (each of 2 dimensions as single-channel matrix).
#'
#' IMPORTANT NOTE!
#' Please keep in mind that the matrices produced by ninetails pipeline are
#' originally two-dimensional arrays (GASF & GADF combined). Each of the
#' dimensions are plotted alltogether (collapsed) as a single depiction.
#' However, they can be splitted, but this requires additional processing steps.
#' For the purpose of ONT signal classification, this combined GASF + GADF
#' approach turned out to be the most suitable, thus the single-dimension
#' extraction is currently not implemented within ninetails plotting functions
#' (which does not mean it would not be).
#'
#' User can control the size of the plot by defining the dimensions within the
#' code chunk in R/RStudio. However, please keep in mind that the ninetails'
#' default built-in model was trained on 100x100 gasfs.
#'
#' @param gaf_name character string. Name of the given read segment (chunk)
#' for which the gaf is meant to be plotted. This is the name of the given gaf
#' within the gaf_list produced by the \code{\link{create_gaf_list}} function.
#'
#' @param gaf_list A list of gaf matrices organized by the read ID_index.
#' @param save_file logical [TRUE/FALSE]. If TRUE, the gaf plot 100x100 (pixels)
#' would be saved in the current workng directory. If FALSE, the plot would be
#' displayed only in the window. This parameter is set to FALSE by default.
#'
#' @return gramian angular field representing given fragment
#' of nanopore read signal.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#'example_gaf <- ninetails::plot_gaf(
#'  gaf_name = "5c2386e6-32e9-4e15-a5c7-2831f4750b2b_1",
#'  gaf_list = gl,
#'  save_file = TRUE)
#'
#'print(example_gaf)
#'
#'}
plot_gaf <- function(gaf_name,
                     gaf_list,
                     save_file = FALSE) {
  #assertions
  if (missing(gaf_name)) {
    stop(
      "Gaf_name is missing. Please provide a valid gaf_name argument.",
      call. = FALSE
    )
  }

  if (missing(gaf_list)) {
    stop(
      "List of GAFs is missing. Please provide a valid gaf_list argument.",
      call. = FALSE
    )
  }

  assert_condition(
    is.list(gaf_list),
    paste(
      "Given gaf_list object is not a list. Please provide a valid argument."
    )
  )
  assert_condition(
    gaf_name %in% names(gaf_list),
    "Given gaf_list does not contain provided gaf_name. Please provide a valid gaf_name argument."
  )

  #extract gaf of interest
  gaf <- gaf_list[[gaf_name]]
  #reshape the data so the ggplot will accept their format
  gaf <- reshape2::melt(gaf)

  #plot
  plt <- gaf %>%
    ggplot2::ggplot(ggplot2::aes(Var2, Var1, fill = value)) +
    ggplot2::geom_raster() +
    ggplot2::scale_fill_gradientn(
      colours = c("red", "green", "blue"),
      guide = "none"
    ) +
    ggplot2::scale_y_continuous(expand = c(0, 0)) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::theme(
      axis.text = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      axis.title = ggplot2::element_blank(),
      panel.background = ggplot2::element_blank(),
      plot.margin = grid::unit(c(0, 0, 0, 0), "mm")
    ) +
    ggplot2::theme_void()

  if (save_file == TRUE) {
    ggplot2::ggsave(
      paste0(gaf_name, ".png"),
      device = "png",
      width = 100,
      height = 100,
      units = "px",
      bg = "transparent"
    )
  }

  return(plt)
}

#' Creates a visual representation of multiple gramian angular fields
#' based on provided gaf_list (plots all gafs from the given list).
#'
#' The function saves the plots to files with predefined size 100x100 pixels.
#'
#' A feature useful for creating custom data sets for network training.
#' It is recommended to use this feature with caution. Producing multiple graphs
#' from extensive data sets may cause the system to crash.
#'
#' This function plots one-channel (100,100,1) as well as
#' multi-channel gafs (e.g. 100,100,2).
#'
#' IMPORTANT NOTE! In current version, this function plots multi-channel matrices
#' in collapsed manner. If one wants to separate color spaces to GASF/GADF
#' channels or to R,G,B space, this function would not be suitable. The data
#' would require additional processing steps!
#'
#' @param gaf_list A list of gaf matrices organized by the read ID_index.
#'
#' @param num_cores numeric [1]. Number of physical cores to use in processing
#' the data. Do not exceed 1 less than the number of cores at your disposal.
#'
#' @return multiple png files containing gramian angular fields representing
#' given fragment of nanopore read signal.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' ninetails::plot_multiple_gaf(gaf_list = gl, num_cores = 10)
#'
#'}

plot_multiple_gaf <- function(gaf_list, num_cores) {

  #assertions
  if (missing(gaf_list)) {
    stop(
      "List of GAFs is missing. Please provide a valid gaf_list argument.",
      call. = FALSE
    )
  }

  if (missing(num_cores)) {
    stop(
      "Number of declared cores is missing. Please provide a valid num_cores argument.",
      call. = FALSE
    )
  }

  assert_condition(
    is.list(gaf_list),
    paste(
      "Given gaf_list object is not a list. Please provide a valid argument."
    )
  )
  assert_condition(
    is.numeric(num_cores),
    paste0(
      "Declared core number must be numeric. Please provide a valid argument."
    )
  )

  # creating cluster for parallel computing
  my_cluster <- parallel::makeCluster(num_cores)
  on.exit(parallel::stopCluster(my_cluster))

  doSNOW::registerDoSNOW(my_cluster)
  `%dopar%` <- foreach::`%dopar%`
  `%do%` <- foreach::`%do%`

  # this is list of indexes required for parallel computing; the main list is split for chunks
  index_list = split(
    1:length(names(gaf_list)),
    ceiling(1:length(names(gaf_list)) / 100)
  )

  # header for progress bar
  cat(paste('Drawing graphs...', '\n', sep = ''))

  # progress bar
  pb <- utils::txtProgressBar(
    min = 0,
    max = length(index_list),
    style = 3,
    width = 50,
    char = "=",
    file = stderr()
  )

  #create empty list for extracted data
  plot_list = list()

  # loop for parallel extraction
  for (indx in 1:length(index_list)) {
    plot_list <- c(
      plot_list,
      foreach::foreach(nam = names(gaf_list)[index_list[[indx]]]) %dopar%
        ninetails::plot_gaf(nam, gaf_list, save_file = FALSE)
    )
    utils::setTxtProgressBar(pb, indx)
  }

  #label each signal according to corresponding read name to avoid confusion
  gaf_names <- names(gaf_list)
  names(plot_list) <- gaf_names

  #plot all the files
  mapply(
    ggplot2::ggsave,
    file = paste0(names(plot_list), ".png"),
    plot = plot_list,
    device = "png",
    width = 100,
    height = 100,
    units = "px",
    bg = "transparent"
  )
}


################################################################################
# DATA EXPLORATORY PLOTS
################################################################################

#' Plotting read classes data per category assigned to the analyzed reads.
#'
#' This function requires as input the dataframe with read_classes provided by
#' ninetails pipeline. Function works in 3 flavours, by plotting either: \itemize{
#' \item detailed classification (based on column "comments")
#' \item crude classification (based on column "class")
#' \item reads decorated with non-As exclusively
#' }
#'
#' Function  based on the Nanotail equivalent: https://github.com/LRB-IIMCB/nanotail
#' Many thanks to smeagol (Pawel Krawczyk) for advice & support!
#'
#' @param class_data A dataframe or tibble containing read_classes predictions
#' made by ninetails pipeline
#'
#' @param grouping_factor character string. A grouping variable (e.g. "sample_name")
#'
#' @param frequency logical [TRUE/FALSE]. If TRUE, the frequency will be plotted.
#' If FALSE, raw counts will be shown. This parameter is set to TRUE by default.
#'
#' @param type character string ["R"/"N"/"A"]. This variable controls the level
#' of detail of the resulting plot:
#' \itemize{
#' \item "R" - detailed classification (based on column "comments")
#' \item "N" - crude classification (based on column "class")
#' \item "A" - reads decorated with non-As exclusively
#' }
#' By default, the "R" option is set.
#'
#' @return ggplot object with read class prediction
#' @export
#'
#' @examples
#'\dontrun{
#'
#' ninetails::plot_class_counts(class_data=read_classes_dataframe,
#'                              grouping_factor="sample_name",
#'                              frequency=TRUE,
#'                              type="R")
#' }
#'
#'
plot_class_counts <- function(class_data,
                              grouping_factor = NA,
                              frequency = TRUE,
                              type = "R") {

  #assertions
  if (missing(class_data)) {
    stop(
      "Class_data is missing. Please provide a valid class_data argument",
      call. = FALSE
    )
  }

  #else: make sure that it is an object with rows
  if (!is.data.frame(class_data) || nrow(class_data) == 0) {
    stop(
      "Empty data frame provided as an input (class_data). Please provide valid input"
    )
  }

  assert_condition(
    is.logical(frequency),
    "Non-boolean value provided for option frequency"
  )
  assert_condition(
    is.character(type),
    "Non-character argument is not alowed for `type`. Please provide valid type (choose from: 'R', 'N', 'A')"
  )

  if (type == "R") {
    class_counts <- ninetails::count_class(
      class_data = class_data,
      grouping_factor = grouping_factor,
      detailed = TRUE
    )

    basic_colnames = c("comments", "n")
    assert_condition(
      basic_colnames[1] %in% colnames(class_counts),
      "comments column is missing in the input. Invalid output of count_class()."
    )
    assert_condition(
      basic_colnames[2] %in% colnames(class_counts),
      "n column is missing in the input. Invalid output of count_class()."
    )

    # Detect pipeline type: BAC (dorado DRS) and QCF (guppy) are mutually exclusive
    # UNM appears when unfiltered BAM is used (pipeline-agnostic)
    has_bac <- "BAC" %in% class_counts$comments
    has_unm <- "UNM" %in% class_counts$comments

    if (has_unm && has_bac) {
      class_counts$comments <- factor(
        class_counts$comments,
        levels = c("UNM", "NIN", "IRL", "BAC", "MPU", "MAU", "YAY")
      )
    } else if (has_unm && !has_bac) {
      class_counts$comments <- factor(
        class_counts$comments,
        levels = c("UNM", "NIN", "IRL", "QCF", "MPU", "MAU", "YAY")
      )
    } else if (!has_unm && has_bac) {
      class_counts$comments <- factor(
        class_counts$comments,
        levels = c("NIN", "IRL", "BAC", "MPU", "MAU", "YAY")
      )
    } else {
      class_counts$comments <- factor(
        class_counts$comments,
        levels = c("NIN", "IRL", "QCF", "MPU", "MAU", "YAY")
      )
    }

    if (ncol(class_counts) > 2) {
      grouping_colname = setdiff(colnames(class_counts), basic_colnames)

      class_plot <- ggplot2::ggplot(
        class_counts,
        ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = comments, y = n)
      ) +
        ggplot2::ylab("count") +
        ggplot2::theme_bw() +
        ggplot2::labs(
          x = "\nsample",
          fill = "Class:",
          title = "Assigned read classes"
        )
      if (frequency) {
        class_plot <- class_plot +
          ggplot2::geom_bar(stat = "identity", position = "fill") +
          ggplot2::ylab("frequency")
      } else {
        class_plot <- class_plot +
          ggplot2::geom_bar(stat = "identity", position = "stack") +
          ggplot2::ylab("count")
      }
      class_plot <- class_plot +
        ggplot2::labs(
          x = "\nsample",
          fill = "Class:",
          title = "Assigned read classes"
        )
    } else {
      class_plot <- ggplot2::ggplot(
        class_counts,
        ggplot2::aes(x = comments, y = n)
      ) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::labs(
          x = "\nsample",
          y = "count\n",
          fill = "Class:",
          title = "Assigned read classes"
        )
    }

    # Base palette shared across all branches
    base_values <- c(
      "YAY" = "#ff6600",
      "MAU" = "#00aad4",
      "MPU" = "#cccccc",
      "IRL" = "#4d4d4d",
      "NIN" = "#1a1a1a",
      "UNM" = "#8b5e8b"
    )
    base_labels <- c(
      "YAY" = "move transition present, nonA residue detected",
      "MAU" = "move transition absent, nonA residue undetected",
      "MPU" = "move transition present, nonA residue undetected",
      "IRL" = "insufficient tail length (<10nt)",
      "NIN" = "not included in the analysis (pass only = T)",
      "UNM" = "unmapped read"
    )

    if (has_bac) {
      palette_values <- c(base_values, "BAC" = "#808080")
      palette_labels <- c(base_labels, "BAC" = "bad poly(A) coordinates")
    } else {
      palette_values <- c(base_values, "QCF" = "#808080")
      palette_labels <- c(base_labels, "QCF" = "nanopolish qc failed")
    }

    class_plot <- class_plot +
      ggplot2::scale_fill_manual(
        values = palette_values,
        labels = palette_labels
      )

  } else if (type == "N") {
    class_counts <- ninetails::count_class(
      class_data = class_data,
      grouping_factor = grouping_factor,
      detailed = FALSE
    )

    basic_colnames = c("class", "n")
    assert_condition(
      basic_colnames[1] %in% colnames(class_counts),
      "class column is missing in the input. Invalid output of count_class()."
    )
    assert_condition(
      basic_colnames[2] %in% colnames(class_counts),
      "n column is missing in the input. Invalid output of count_class()."
    )

    # [bug fix] Build factor levels and palette from classes actually present
    # in the data, preserving canonical stack order. This prevents color
    # misassignment when one or more categories are absent from the dataset.
    full_palette <- c(
      "decorated"    = "#ff6600",
      "blank"        = "#00aad4",
      "unclassified" = "#808080"
    )
    canonical_order <- c("unclassified", "blank", "decorated")
    present_classes <- unique(as.character(class_counts$class))
    active_levels <- intersect(canonical_order, present_classes)
    active_palette <- full_palette[active_levels]

    # [bug fix] ungroup() before mutate() to prevent dplyr's grouped_df $<-
    # method from re-asserting the old factor levels baked into the group
    # structure by fct_relevel() inside count_class(). as.character() breaks
    # any inherited factor encoding before the canonical factor is constructed.
    class_counts <- class_counts %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        class = factor(as.character(class), levels = active_levels)
      )

    if (ncol(class_counts) > 2) {
      grouping_colname = setdiff(colnames(class_counts), basic_colnames)

      class_plot <- ggplot2::ggplot(
        class_counts,
        ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = class, y = n)
      ) +
        ggplot2::ylab("count") +
        ggplot2::theme_bw() +
        ggplot2::labs(
          x = "\nsample",
          fill = "Class:",
          title = "Assigned read classes"
        )
      if (frequency) {
        class_plot <- class_plot +
          ggplot2::geom_bar(stat = "identity", position = "fill") +
          ggplot2::ylab("frequency")
      } else {
        class_plot <- class_plot +
          ggplot2::geom_bar(stat = "identity", position = "stack") +
          ggplot2::ylab("count")
      }
      class_plot <- class_plot +
        ggplot2::labs(
          x = "\nsample",
          fill = "Class:",
          title = "Assigned read classes"
        )
    } else {
      class_plot <- ggplot2::ggplot(
        class_counts,
        ggplot2::aes(x = class, y = n)
      ) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::labs(
          x = "\nsample",
          y = "count\n",
          fill = "Class:",
          title = "Assigned read classes"
        )
    }

    class_plot <- class_plot +
      ggplot2::scale_fill_manual(values = active_palette)

  } else if (type == "A") {
    class_counts <- ninetails::count_class(
      class_data = class_data,
      grouping_factor = grouping_factor,
      detailed = FALSE
    )

    basic_colnames = c("class", "n")
    assert_condition(
      basic_colnames[1] %in% colnames(class_counts),
      "class column is missing in the input. Invalid output of count_class()."
    )
    assert_condition(
      basic_colnames[2] %in% colnames(class_counts),
      "n column is missing in the input. Invalid output of count_class()."
    )

    class_counts$class <- factor(
      class_counts$class,
      levels = c("unclassified", "blank", "decorated")
    )

    if (ncol(class_counts) > 2) {
      grouping_colname = setdiff(colnames(class_counts), basic_colnames)

      if (frequency) {
        class_counts <- class_counts %>%
          dplyr::left_join(
            class_counts %>%
              dplyr::group_by(!!rlang::sym(grouping_colname)) %>%
              dplyr::summarize(total = sum(n))
          ) %>%
          dplyr::ungroup() %>%
          dplyr::filter(class == "decorated") %>%
          dplyr::mutate(prop = n / total)

        class_plot <- ggplot2::ggplot(
          class_counts,
          ggplot2::aes(
            x = !!rlang::sym(grouping_colname),
            fill = class,
            y = prop
          )
        ) +
          ggplot2::ylab("count") +
          ggplot2::theme_bw() +
          ggplot2::labs(
            x = "\nsample",
            fill = "Class:",
            title = "Reads with non-As in poly(A)"
          ) +
          ggplot2::geom_bar(stat = "identity", position = "stack") +
          ggplot2::ylab("frequency")
      } else {
        class_plot <- ggplot2::ggplot(
          class_counts %>% dplyr::filter(class == "decorated"),
          ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = class, y = n)
        ) +
          ggplot2::ylab("count") +
          ggplot2::theme_bw() +
          ggplot2::labs(
            x = "\nsample",
            fill = "Class:",
            title = "Reads with non-As in poly(A)"
          ) +
          ggplot2::geom_bar(stat = "identity", position = "stack") +
          ggplot2::ylab("count")
      }
    } else {
      class_plot <- ggplot2::ggplot(
        class_counts %>% dplyr::filter(class == "decorated"),
        ggplot2::aes(x = class, y = n)
      ) +
        ggplot2::geom_bar(stat = "identity") +
        ggplot2::labs(
          x = "\nsample",
          y = "count\n",
          fill = "Class:",
          title = "Reads with non-As in poly(A)"
        )
    }

    class_plot <- class_plot +
      ggplot2::scale_fill_manual(values = c("decorated" = "#ff6600"))
  } else {
    stop(
      "Wrong type of plot defined. Please provide a valid type (choose from: 'R', 'N', 'A')",
      call. = FALSE
    )
  }

  return(class_plot)
}

#' Plot counts of nonadenosine residues found in ninetails output data
#'
#' This function may report the non-A occurrences in two flavours: by read
#' or by residue. To illustrate this, let's have a look at the following example:
#'
#' read_1:
#' contains 3xU residues
#'
#' read_2:
#' contains 2xC residue, 1xG residue, 1xU residue
#'
#' function launched in by read mode (by_read==TRUE):
#' read_1 - taken into account once, because it non-As of the same (single) type
#' read_2 - taken into account thrice, because it has non-As of three types
#'
#' function launched in by residue mode (by_read==FALSE):
#' read_1 - taken into account thrice, because it has 3 non-A residues reported
#' read_2 - taken into account fourfold, because it has 4 nonAs reported
#'
#' The user can switch between those modes depending on the desired informations
#' to be reported.
#'
#' @param residue_data A dataframe or tibble containig non-A residue predictions
#' made by ninetails pipeline
#'
#' @param grouping_factor grouping variable (e.g. "sample_name")
#'
#' @param by_read logical [TRUE/FALSE]. If TRUE, the count/frequency data
#' per reads with given residues will be plotted (i.e. how many reads contain
#' given residue. If FALSE, the number of residues will be plotted).
#' Set to FALSE by default.
#'
#' @param frequency logical [TRUE/FALSE]. If TRUE, the frequency will be plotted.
#' If FALSE, raw counts will be shown. This parameter is set to TRUE by default.
#'
#' @return a ggplot2 object
#' @export
#'
#' @examples
#'\dontrun{
#' ninetails::plot_residue_counts(residue_data=nonadenosine_residues_dataframe,
#'                                grouping_factor="sample_name",
#'                                frequency=TRUE)
#' }
plot_residue_counts <- function(residue_data,
                                grouping_factor = NA,
                                by_read = FALSE,
                                frequency = TRUE) {

  #assertions
  if (missing(residue_data)) {
    stop(
      "Residue_data dataframe is missing. Please provide a valid residue_data argument",
      call. = FALSE
    )
  }

  #else: make sure that it is an object with rows
  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input"
    )
  }

  if (by_read == TRUE) {
    residue_data2 <- residue_data[
      !duplicated(residue_data[c("readname", "prediction")]),
    ]
    residue_counts <- ninetails::count_residues(
      residue_data = residue_data2,
      grouping_factor = grouping_factor
    )
    title_suffix <- "reported by read"
  } else {
    residue_counts <- ninetails::count_residues(
      residue_data = residue_data,
      grouping_factor = grouping_factor
    )
    title_suffix <- "reported by residue"
  }

  basic_colnames = c("prediction", "n")
  assert_condition(
    basic_colnames[1] %in% colnames(residue_counts),
    "prediction column is missing in the input. Invalid output of count_residues()."
  )
  assert_condition(
    basic_colnames[2] %in% colnames(residue_counts),
    "n column is missing in the input. Invalid output of count_residues()."
  )

  assert_condition(
    is.logical(by_read),
    "Non-boolean value provided for option by_read"
  )
  assert_condition(
    is.logical(frequency),
    "Non-boolean value provided for option frequency"
  )

  # if there were multiple samples compared
  if (ncol(residue_counts) > 2) {
    grouping_colname = setdiff(colnames(residue_counts), basic_colnames)

    if (frequency) {
      residue_counts <- residue_counts %>%
        tidyr::pivot_wider(names_from = prediction, values_from = n, values_fill = 0) %>%
        dplyr::mutate(
          total = C + G + U,
          pC = C / total,
          pG = G / total,
          pU = U / total
        ) %>%
        dplyr::select(!!rlang::sym(grouping_colname), pC, pG, pU) %>%
        dplyr::rename(C = pC, G = pG, U = pU) %>%
        tidyr::gather(key = prediction, value = n, C:G:U)

      #unify factor levels
      residue_counts$prediction <- factor(
        residue_counts$prediction,
        levels = c("C", "G", "U")
      )

      residue_plot <- ggplot2::ggplot(
        residue_counts,
        ggplot2::aes(
          x = !!rlang::sym(grouping_colname),
          fill = prediction,
          y = n
        )
      ) +
        ggplot2::ylab("frequency") +
        ggplot2::theme_bw() +
        ggplot2::labs(
          x = "\nsample",
          fill = "Residue:",
          title = paste0("Non-A residue frequency ", title_suffix)
        ) +
        ggplot2::geom_bar(stat = "identity", position = "dodge")
    } else {
      residue_plot <- ggplot2::ggplot(
        residue_counts,
        ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = prediction, y = n)
      ) +
        ggplot2::geom_bar(stat = "identity", position = "dodge") +
        ggplot2::ylab("count") +
        ggplot2::theme_bw() +
        ggplot2::labs(
          x = "\nsample",
          fill = "Residue:",
          title = paste0("Non-A residue counts ", title_suffix)
        )
    }

  } else {
    residue_plot <- ggplot2::ggplot(
      residue_counts,
      ggplot2::aes(x = prediction, y = n)
    ) +
      ggplot2::geom_bar(stat = "identity") +
      ggplot2::labs(
        x = "\nsample",
        y = "count\n",
        fill = "Residue:",
        title = paste0("Non-A residue counts ", title_suffix)
      )
  }

  #color scheme
  residue_plot <- residue_plot +
    ggplot2::scale_fill_manual(values = c("#3a424f", "#50a675", "#b0bdd4"))

  return(residue_plot)
}

#' Plots qc data (qc_tag) inherited from nanopolish polya function.
#'
#' Provides insight into the proportion of each quality tag category per sample
#' or experiment condition defined by the user.
#'
#' This is the ninetails' implementation of the
#' \code{\link[nanotail:plot_nanopolish_qc]{name}} function originally written
#' by P. Krawczyk (smeagol) and incorporated within the NanoTail package.
#'
#' For original source code, see:
#' https://github.com/LRB-IIMCB/nanotail/blob/master/R/polya_plots.R
#'
#' The variable names were adjusted according to the naming convention within
#' ninetails to avoid confusion.
#'
#' Many thanks to the author of original source code for help and advice.
#'
#' @param processing_info the output of nanopolish_qc function
#'
#' @param frequency logical [TRUE/FALSE].
#'
#' @return a ggplot object
#' @export
#'
#'
plot_nanopolish_qc <- function(processing_info, frequency = TRUE) {

  #assertions
  if (missing(processing_info)) {
    stop(
      "Nanopolish processing info is missing. Please provide a valid processing_info argument",
      call. = FALSE
    )
  }

  if (!is.data.frame(processing_info) || nrow(processing_info) == 0) {
    stop(
      "Empty data frame provided as an input (processing_info). Please provide valid input"
    )
  }

  basic_colnames = c("qc_tag", "n")
  assert_condition(
    basic_colnames[1] %in% colnames(processing_info),
    "qc_tag column is missing in the input. Is that valid output of nanopolish_qc()?"
  )
  assert_condition(
    basic_colnames[2] %in% colnames(processing_info),
    "n column is missing in the input. Is that valid output of nanopolish_qc()?"
  )
  assert_condition(
    is.logical(frequency),
    "Non-boolean value provided for option frequency"
  )

  # if there were multiple samples compared
  if (ncol(processing_info) > 2) {
    grouping_colname = setdiff(colnames(processing_info), basic_colnames)
    nanopolish_qc_plot <- ggplot2::ggplot(
      processing_info,
      ggplot2::aes(x = !!rlang::sym(grouping_colname), fill = qc_tag, y = n)
    )
    if (frequency) {
      nanopolish_qc_plot <- nanopolish_qc_plot +
        ggplot2::geom_bar(stat = "identity", position = "fill") +
        ggplot2::labs(
          x = "\nsample",
          y = "frequency\n",
          fill = "Nanopolish QC tag:"
        ) +
        ggplot2::ggtitle("Read frequency plot")
    } else {
      nanopolish_qc_plot <- nanopolish_qc_plot +
        ggplot2::geom_bar(stat = "identity", position = "stack") +
        ggplot2::labs(
          x = "\nsample",
          y = "count\n",
          fill = "Nanopolish QC tag:"
        ) +
        ggplot2::ggtitle("Read count plot")
    }
    nanopolish_qc_plot <- nanopolish_qc_plot +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, vjust = 0.7)
      )
  } else {
    nanopolish_qc_plot <- ggplot2::ggplot(
      processing_info,
      ggplot2::aes(x = qc_tag, y = n)
    ) +
      ggplot2::geom_bar(stat = "identity")
  }

  #define color values & theme
  nanopolish_qc_plot <- nanopolish_qc_plot +
    ggplot2::theme_bw() +
    ggplot2::scale_fill_manual(
      values = c("#D7191C", "#FDAE61", "#FFFFBF", "#ABD9E9", "#2C7BB6")
    )

  return(nanopolish_qc_plot)
}


#' Plots poly(A) tail length (or estimated non-A position) distribution
#' in analyzed sample(s).
#'
#' This function plots distributions of either poly(A) tail lengths or estimated
#' non-A residues' positions across the dataset using the user-predefned grouping
#' variable (e.g. samples, conditions etc.). The grouping variable must be a
#' column within the input dataset passed to the function.
#'
#' User can specify this in samples_table if the ninetails pipeline output is
#' intended to be loaded into R session by \code{\link{read_residue_multiple}}
#' and \code{\link{read_class_multiple}} functions or added manually by
#' other means.
#'
#' The function takes as an input merged ninetails' output dataset, which can be
#' produced with the \code{\link{merge_nonA_tables}} function.
#'
#' The function allows to mark measures of central tendency, either mean, median
#' or mode (as vertical dashed line). One of these values may be shown on the plot
#' with additional caption in lower right corner. This is an optional feature.
#'
#' Mean and median are computed using base R functions.
#'
#' The mode value (if specified by value_to_show argument) is computed using
#' the \code{\link{get_mode}} function. This is a custom helper function written
#' based on this thread: https://stackoverflow.com/questions/2547402/how-to-find-the-statistical-mode
#'
#'
#' This returns the density mode for
#' normalized data to avoid unexpected results (messed-up plots) which may occur
#' if the distribution is bi- or multimodal.
#'
#' This is the ninetails' implementation of plot_polya_distribution()
#' from Nanotail backage by P. Krawczyk (smaegol) written under
#' author's permission.
#'
#' The original code is available here:
#' https://github.com/smaegol/nanotail/blob/master/R/polya_plots.R
#'
#' The function was simplified & adjusted to ninetails' naming convention
#' to avoid confusion & overwriting, if both packages are loaded in the same
#' R session.
#'
#' @param input_data the ninetails pipeline output data preprocessed with the
#' \code{\link{merge_nonA_tables}} function or residue_data or other suitable data
#'
#' @param variable_to_plot [character] string, the variable to be plotted defined
#' by the user. By default (if not provided by the user) the polya_length would
#' be plotted. Note that this variable has to be the column of input_data.
#'
#' @param grouping_factor [character] string, the grouping variable defined
#' by the user. Note that this variable has to be the column of input_data.
#'
#' @param max_length [numeric] maximum length of plotted tail data
#'
#' @param value_to_show [character] string; one of the measures of central
#' tendency: either the "mode", the "median" or the "mean" value, which user
#' wants to be displayed on the plot. By default, none is specified.
#'
#' @param ndensity logical [TRUE/FALSE]. If TRUE, the normalized density would
#' be shown. If false - the data would not be normalized. It is set to "TRUE"
#' by default.
#'
#' @param title logical [TRUE/FALSE]. If TRUE, the title + subtitles would be
#' displayed. If not - the title & subtitle would not be visible.
#'
#' @return a ggplot object
#'
#' @export
#'
#' @examples
#'\dontrun{
#'
#' plt <- ninetails::plot_tail_distribution(input_data = merged_nonA_tables,
#'                                          variable_to_plot = "polya_length",
#'                                          grouping_factor = "group",
#'                                          max_length = 200,
#'                                          value_to_show = "median",
#'                                          ndensity=T,
#'                                          title=F)
#'
#'
#'}
plot_tail_distribution <- function(input_data,
                                   variable_to_plot = "polya_length",
                                   grouping_factor = NA,
                                   max_length = NA,
                                   value_to_show = NA,
                                   ndensity = T,
                                   title = F) {

  # Assertions
  if (missing(input_data)) {
    stop(
      "Ninetails data are missing. Please provide a valid input_data argument",
      call. = FALSE
    )
  }

  assert_condition(
    is.character(variable_to_plot),
    paste0(
      "Variable_to_plot must be a string. Please provide a valid argument."
    )
  )

  if (variable_to_plot == "polya_length") {
    x_caption <- ggplot2::xlab("poly(A) length")
    plot_title <- "Poly(A) length distribution"
  } else if (variable_to_plot == "est_nonA_pos") {
    x_caption <- ggplot2::xlab("estimated non-A position")
    plot_title <- "Non-A residues distribution"
  } else {
    x_caption <- ggplot2::xlab(variable_to_plot)
    plot_title <- paste0(variable_to_plot, "distribution")
  }

  if (!is.na(grouping_factor)) {
    assert_condition(
      grouping_factor %in% colnames(input_data),
      paste0(grouping_factor, " is not a column of input dataset")
    )

    plot_tails <- ggplot2::ggplot(
      input_data,
      ggplot2::aes(
        x = !!rlang::sym(variable_to_plot),
        color = !!rlang::sym(grouping_factor)
      )
    ) +
      x_caption
  } else {
    plot_tails <- ggplot2::ggplot(
      input_data,
      ggplot2::aes(x = !!rlang::sym(variable_to_plot))
    ) +
      x_caption
  }

  if (!is.na(max_length)) {
    assert_condition(
      is.numeric(max_length),
      "Please provide numeric value for max_length"
    )
    plot_tails <- plot_tails +
      ggplot2::scale_x_continuous(limits = c(0, max_length))
  }

  if (ndensity) {
    plot_tails <- plot_tails +
      ggplot2::geom_line(
        stat = "density",
        size = 1,
        ggplot2::aes(y = ..ndensity..)
      ) +
      ggplot2::ylab("normalized density")
  } else {
    plot_tails <- plot_tails +
      ggplot2::geom_line(
        stat = "density",
        size = 1,
        ggplot2::aes(y = ..density..)
      ) +
      ggplot2::ylab("density")
  }

  if (!is.na(value_to_show)) {
    if (value_to_show == "median") {
      center_value = "median_value"
      center_values <- input_data %>%
        dplyr::group_by(!!rlang::sym(grouping_factor)) %>%
        dplyr::summarize(
          median_value = stats::median(polya_length, na.rm = TRUE)
        )
    } else if (value_to_show == "mean") {
      center_value = "mean_value"
      center_values <- input_data %>%
        dplyr::group_by(!!rlang::sym(grouping_factor)) %>%
        dplyr::summarize(mean_value = mean(polya_length, na.rm = TRUE))
    } else if (value_to_show == "mode") {
      center_value = "mode_value"
      center_values <- input_data %>%
        dplyr::group_by(!!rlang::sym(grouping_factor)) %>%
        dplyr::summarize(
          mode_value = get_mode(polya_length, na.rm = TRUE, method = "density")
        )
    } else {
      stop(
        "Wrong value_to_show specified (should be 'median', 'mode', 'mean' or none (NA)"
      )
    }

    plot_tails <- plot_tails +
      ggplot2::geom_vline(
        data = center_values,
        ggplot2::aes(
          xintercept = !!rlang::sym(center_value),
          color = !!rlang::sym(grouping_factor)
        ),
        linetype = "longdash",
        show.legend = FALSE
      )
  } else {
    plot_tails <- plot_tails
  }

  plot_tails <- plot_tails +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_bw()

  if (title) {
    plot_tails <- plot_tails +
      ggplot2::labs(
        title = plot_title,
        caption = paste0("Dashed lines - ", value_to_show, " values\n")
      )
  }

  return(plot_tails)
}

#' Plot panel characteristics of ninetails output
#'
#' Generates a five-panel summary visualization describing read categories,
#' poly(A) tail properties, and non-A residue distributions derived from
#' the ninetails pipeline output. Those panel charts provide the most comprehensive
#' characterization of a given pool of reads (representing particular transcript
#' or set of transcripts, respectively).
#'
#' The function assembles panels A-E into a patchwork layout:
#' \itemize{
#'   \item \strong{A} - Read categories (blank, non-A containing, total)
#'   \item \strong{B} - Counts of reads containing C, G, or U residues
#'   \item \strong{C} - Distribution of poly(A) tail lengths
#'   \item \strong{D} - Normalized distribution of non-A positions
#'   \item \strong{E} - Raw distribution of non-A positions
#' }
#'
#' @section Internal column filtering:
#'
#' This function internally subsets input data to a predefined set of columns.
#' Any additional columns present in the input data frames are silently dropped.
#' Therefore, all columns listed below must be present in the supplied inputs.
#'
#' @section Required columns:
#'
#' \subsection{input_residue_data}{
#'
#' Must contain at least the following columns:
#'
#' \describe{
#'   \item{readname}{Character. Unique read identifier.}
#'   \item{prediction}{Character or factor. Predicted non-A residue
#'   (e.g., "C", "G", "U").}
#'   \item{est_nonA_pos}{Numeric. Estimated position of the non-A residue
#'   within the poly(A) tail.}
#'   \item{polya_length}{Numeric. Estimated poly(A) tail length.}
#' }
#'
#' These columns are used for:
#' \itemize{
#'   \item binning positions and tail lengths (Panels D and E),
#'   \item computing normalized residue frequencies,
#'   \item generating residue-level counts and labels.
#' }
#'
#' }
#'
#' \subsection{input_class_data (if supplied)}{
#'
#' Must contain at least:
#'
#' \describe{
#'   \item{readname}{Character. Required for merging with residue data.}
#'   \item{group}{Character or factor. Experimental group identifier.}
#' }
#'
#' This input is internally merged with \code{input_residue_data} using
#' \code{\link{merge_nonA_tables}}.
#'
#' }
#'
#' \subsection{input_merged_nonA_tables_data (if supplied)}{
#'
#' Must be the output of \code{\link{merge_nonA_tables}} and contain at least
#' the following columns (used for tail distribution, summarization and plotting):
#'
#' \describe{
#'   \item{sample}{Character. Sample identifier.}
#'   \item{group}{Character or factor. Experimental group identifier.}
#'   \item{readname}{Character. Unique read identifier.}
#'   \item{prediction}{Character or factor. Non-A residue prediction.}
#'   \item{est_nonA_pos}{Numeric. Estimated non-A position.}
#'   \item{polya_length}{Numeric. Poly(A) tail length.}
#'   \item{class}{Character. Read classification label.}
#'   \item{comments}{Character. Additional classification comments.}
#'   \item{transcript}{Character. Transcript name.}
#'   \item{ensembl_transcript_id_full}{Character. Full Ensembl transcript ID.}
#'   \item{ensembl_transcript_id_short}{Character. Short Ensembl transcript ID.}
#'   \item{prediction_C}{Numeric or logical. Indicator/count of C residues.}
#'   \item{prediction_G}{Numeric or logical. Indicator/count of G residues.}
#'   \item{prediction_U}{Numeric or logical. Indicator/count of U residues.}
#'   \item{nonA_residues}{Character. Encoded non-A residue information;
#'   \code{NA} indicates blank tail.}
#' }
#'
#' These columns are required because they are internally retained for:
#' \itemize{
#'   \item classification summaries (Panels A and B),
#'   \item tail length distributions (Panel C),
#'   \item grouping and normalization logic,
#'   \item detection of blank vs non-A containing reads.
#' }
#'
#' }
#'
#' @section Single-group requirement:
#'
#' The input data must represent exactly one experimental group.
#' If multiple unique values are detected in the \code{group} column,
#' the function stops with an error.
#'
#' Multiple samples within a single group are allowed.
#'
#' @param input_residue_data Data frame containing non-A residue predictions.
#'
#' @param input_class_data Optional data frame containing read classification
#' output from ninetails. Mutually exclusive with
#' \code{input_merged_nonA_tables_data}.
#'
#' @param input_merged_nonA_tables_data Optional data frame returned by
#' \code{\link{merge_nonA_tables}}. Mutually exclusive with
#' \code{input_class_data}.
#'
#' @param type Character string. Either \code{"default"} or \code{"moderna"}.
#' The \code{"moderna"} option marks the default UCUAG pentamer position (100 nt).
#'
#' @param max_length Numeric. Maximum poly(A) tail length displayed
#' in distribution panels.
#'
#' @param direction_5_prime Logical. If \code{TRUE} (default), non-A positions
#' are reported from the 5' end of the poly(A) tail. If \code{FALSE},
#' positions are recalculated relative to the 3' end.
#'
#' @return A patchwork-assembled \code{ggplot} object containing panels A-E.
#'
#' @seealso
#' \code{\link{merge_nonA_tables}},
#' \code{\link{summarize_nonA}},
#' \code{\link{plot_tail_distribution}}
#'
#' @examples
#' \dontrun{
#' residue_data_wt <- residue_data[residue_data$group == "WT", ]
#'
#' plot_panel_characteristics(
#'   input_residue_data = residue_data_wt,
#'   input_class_data = class_data_wt,
#'   type = "default",
#'   max_length = 100
#' )
#' }
#'
#' @export

plot_panel_characteristics <- function(input_residue_data,
                                       input_class_data = NULL,
                                       input_merged_nonA_tables_data = NULL,
                                       type = "default",
                                       max_length = 300,
                                       direction_5_prime = TRUE) {

  # ASSERTIONS
  ##############################################################################

  if (!is.na(max_length)) {
    assert_condition(
      is.numeric(max_length),
      "Please provide numeric value for max_length"
    )
  }

  if (!is.data.frame(input_residue_data) || nrow(input_residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (input_residue_data). Please provide valid input"
    )
  }

  assert_condition(
    is.character(type),
    "Type must be a string (either 'default' or 'moderna'). Please provide a valid argument."
  )

  if (is.null(input_class_data) && is.null(input_merged_nonA_tables_data)) {
    stop(
      "At least one dataframe should be provided - either input_class_data or input_merged_nonA_tables_data"
    )
  }
  if (!is.null(input_class_data) && !is.null(input_merged_nonA_tables_data)) {
    stop(
      "Only one dataframe should be provided - either input_class_data or input_merged_nonA_tables_data"
    )
  }

  # Validate single group requirement
  if ("group" %in% colnames(input_residue_data)) {
    n_groups_residue <- length(unique(input_residue_data$group))
    if (n_groups_residue > 1) {
      stop(
        paste0(
          "Multiple groups detected in input_residue_data (found: ",
          n_groups_residue, " groups). ",
          "This function is designed for single-group visualization. ",
          "Please filter your data to a single group before calling this function. ",
          "Example: input_residue_data[input_residue_data$group == 'your_group', ]"
        ),
        call. = FALSE
      )
    }
  }

  if (!is.null(input_class_data) && "group" %in% colnames(input_class_data)) {
    n_groups_class <- length(unique(input_class_data$group))
    if (n_groups_class > 1) {
      stop(
        paste0(
          "Multiple groups detected in input_class_data (found: ",
          n_groups_class, " groups). ",
          "This function is designed for single-group visualization. ",
          "Please filter your data to a single group before calling this function. ",
          "Example: input_class_data[input_class_data$group == 'your_group', ]"
        ),
        call. = FALSE
      )
    }
  }

  if (!is.null(input_merged_nonA_tables_data) && "group" %in% colnames(input_merged_nonA_tables_data)) {
    n_groups_merged <- length(unique(input_merged_nonA_tables_data$group))
    if (n_groups_merged > 1) {
      stop(
        paste0(
          "Multiple groups detected in input_merged_nonA_tables_data (found: ",
          n_groups_merged, " groups). ",
          "This function is designed for single-group visualization. ",
          "Please filter your data to a single group before calling this function. ",
          "Example: input_merged_nonA_tables_data[input_merged_nonA_tables_data$group == 'your_group', ]"
        ),
        call. = FALSE
      )
    }
  }

  # PROCESSING INPUTS
  ##############################################################################

  if (!is.null(input_class_data)) {
    input_merged_nonA_tables_data <- ninetails::merge_nonA_tables(
      residue_data = input_residue_data,
      class_data = input_class_data,
      pass_only = F
    )
  }
  if (!is.null(input_merged_nonA_tables_data)) {
    input_merged_nonA_tables_data <- input_merged_nonA_tables_data
  }

  ## TAIL DISTRIBUTION DATA

  colnames_to_save <- c(
    "sample",
    "group",
    "readname",
    "prediction",
    "est_nonA_pos",
    "polya_length",
    "class",
    "comments",
    "transcript",
    "ensembl_transcript_id_full",
    "ensembl_transcript_id_short",
    "prediction_C",
    "prediction_G",
    "prediction_U",
    "nonA_residues"
  )

  tail_distribution_data <- input_merged_nonA_tables_data %>%
    dplyr::select(
      -dplyr::one_of(setdiff(
        names(input_merged_nonA_tables_data),
        colnames_to_save
      ))
    )

  tail_distribution_data <- dplyr::bind_rows(
    tail_distribution_data %>%
      dplyr::filter(is.na(nonA_residues)) %>%
      dplyr::mutate(type = "blank"),
    tail_distribution_data %>%
      dplyr::filter(!is.na(nonA_residues)) %>%
      dplyr::mutate(type = "nonA"),
    tail_distribution_data %>% dplyr::mutate(type = "total")
  )

  # factor level order! hotfix
  tail_distribution_data$type <- factor(
    tail_distribution_data$type,
    levels = c("nonA", "total", "blank"),
    ordered = TRUE
  )

  ## RESIDUE DATA
  #clean the table from unneeded cols
  colnames_to_save <- c(
    "readname",
    "prediction",
    "est_nonA_pos",
    "polya_length"
  )
  input_residue_data <- input_residue_data %>%
    dplyr::select(
      -dplyr::one_of(setdiff(names(input_residue_data), colnames_to_save))
    ) %>%
    dplyr::group_by(prediction) %>%
    dplyr::add_count() %>%
    dplyr::ungroup() %>%
    dplyr::mutate(label = paste0("(n=", n, ")"))

  if (direction_5_prime == TRUE) {
    # getting rid of decimals
    input_residue_data$round_pos <- round(input_residue_data$est_nonA_pos)
    input_residue_data$round_length <- round(input_residue_data$polya_length)

    # bin columns
    upper_limit <- 5 * ceiling(max(input_residue_data$round_pos) / 5)
    input_residue_data$binned_positions <- cut(
      input_residue_data$round_pos,
      breaks = seq(0, upper_limit, by = 5),
      right = TRUE
    )
    upper_limit <- 5 * ceiling(max(input_residue_data$round_length) / 5)
    input_residue_data$binned_lengths <- cut(
      input_residue_data$round_length,
      breaks = seq(0, upper_limit, by = 5),
      right = TRUE
    )

    #convert intervals into numeric cols with upper value
    input_residue_data$binned_lengths <- gsub(
      ".*\\,",
      "",
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_lengths <- gsub(
      '.{1}$',
      '',
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_lengths <- as.numeric(
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_positions <- gsub(
      ".*\\,",
      "",
      input_residue_data$binned_positions
    )
    input_residue_data$binned_positions <- gsub(
      '.{1}$',
      '',
      input_residue_data$binned_positions
    )
    input_residue_data$binned_positions <- as.numeric(
      input_residue_data$binned_positions
    )

    #adding columns for cumulative counts per positions
    input_residue_data <- input_residue_data %>%
      dplyr::mutate(
        counts_of_reads_equal_or_longer_than_est_position = sapply(
          binned_positions,
          function(x) sum(x <= binned_lengths)
        )
      ) %>%
      dplyr::group_by(binned_positions) %>%
      dplyr::mutate(
        counts_of_reads_with_nonA_in_given_position = dplyr::n()
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        ygreki = counts_of_reads_with_nonA_in_given_position /
          counts_of_reads_equal_or_longer_than_est_position
      )

    group_count <- length(unique(input_residue_data$binned_lengths))

    subtitle_info <- "Non-A positions reported from 5' end"
  } else if (direction_5_prime == FALSE) {
    # replace est_nonA_pos
    input_residue_data <- input_residue_data %>%
      dplyr::mutate(est_nonA_pos_2 = polya_length - est_nonA_pos) %>%
      dplyr::select(-est_nonA_pos) %>%
      dplyr::rename(est_nonA_pos = est_nonA_pos_2)

    # getting rid of decimals
    input_residue_data$round_pos <- round(input_residue_data$est_nonA_pos)
    input_residue_data$round_length <- round(input_residue_data$polya_length)

    # bin columns
    upper_limit <- 5 * ceiling(max(input_residue_data$round_pos) / 5)
    input_residue_data$binned_positions <- cut(
      input_residue_data$round_pos,
      breaks = seq(0, upper_limit, by = 5),
      right = TRUE
    )
    upper_limit <- 5 * ceiling(max(input_residue_data$round_length) / 5)
    input_residue_data$binned_lengths <- cut(
      input_residue_data$round_length,
      breaks = seq(0, upper_limit, by = 5),
      right = TRUE
    )

    #convert intervals into numeric cols with upper value
    input_residue_data$binned_lengths <- gsub(
      ".*\\,",
      "",
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_lengths <- gsub(
      '.{1}$',
      '',
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_lengths <- as.numeric(
      input_residue_data$binned_lengths
    )
    input_residue_data$binned_positions <- gsub(
      ".*\\,",
      "",
      input_residue_data$binned_positions
    )
    input_residue_data$binned_positions <- gsub(
      '.{1}$',
      '',
      input_residue_data$binned_positions
    )
    input_residue_data$binned_positions <- as.numeric(
      input_residue_data$binned_positions
    )

    #adding columns for cumulative counts per positions
    input_residue_data <- input_residue_data %>%
      dplyr::mutate(
        counts_of_reads_equal_or_longer_than_est_position = sapply(
          binned_positions,
          function(x) sum(x <= binned_lengths)
        )
      ) %>%
      dplyr::group_by(binned_positions) %>%
      dplyr::mutate(
        counts_of_reads_with_nonA_in_given_position = dplyr::n()
      ) %>%
      dplyr::ungroup() %>%
      dplyr::mutate(
        ygreki = counts_of_reads_with_nonA_in_given_position /
          counts_of_reads_equal_or_longer_than_est_position
      )

    group_count <- length(unique(input_residue_data$binned_lengths))

    subtitle_info <- "Non-A positions reported from 3' end"
  } else {
    stop(
      "Unknown argument defined. Please provide correct parameter",
      .call = FALSE
    )
  }

  #drop unnecessary columns
  input_residue_data$round_pos <- NULL
  input_residue_data$round_length <- NULL

  ## READ COUNTS FOR METRIC PLOT
  summarized_nonA <- ninetails::summarize_nonA(
    input_merged_nonA_tables_data,
    summary_factors = c("group"),
    transcript_id_column = NULL
  )

  ### split for 2 separate dframes (count, hits)
  summarized_nonA <- lapply(
    split.default(
      summarized_nonA[-(1:3)],
      sub("_.*", "", names(summarized_nonA)[-(1:3)])
    ),
    function(x) cbind(summarized_nonA[1:3], x)
  )
  ###extract only counts
  summarized_nonA <- summarized_nonA[[1]]
  summarized_nonA <- summarized_nonA %>%
    dplyr::select(-polya_median, -polya_mean) %>%
    dplyr::mutate_if(is.numeric, ~ round(., 3)) %>%
    tidyr::pivot_longer(
      cols = dplyr::any_of(c(
        "counts_total",
        "counts_blank",
        "counts_nonA",
        "counts_C",
        "counts_G",
        "counts_U"
      )),
      names_to = "source",
      values_to = "counts"
    )
  summarized_nonA <- summarized_nonA %>%
    dplyr::mutate(
      cat = dplyr::if_else(
        source %in% c("counts_total", "counts_blank", "counts_nonA"),
        "main",
        "mods"
      )
    )

  ### divide into 2 separate subplots for general categories & c,g,u preds
  main_metrics <- summarized_nonA %>%
    dplyr::filter(cat == "main") %>%
    dplyr::mutate(label = paste0("(n=", counts, ")"))
  main_metrics$source <- factor(
    main_metrics$source,
    levels = c("counts_nonA", "counts_blank", "counts_total")
  )

  cgu_metrics <- summarized_nonA %>%
    dplyr::filter(cat == "mods") %>%
    dplyr::mutate(label = paste0("(n=", counts, ")"))
  present_cgu <- intersect(
    c("counts_C", "counts_G", "counts_U"),
    unique(cgu_metrics$source)
  )
  cgu_metrics$source <- factor(cgu_metrics$source, levels = present_cgu)

  full_cgu_palette <- c(counts_C = "#3a424f", counts_G = "#50a675", counts_U = "#b0bdd4")
  full_cgu_labels <- c(counts_C = "reads with C", counts_G = "reads with G", counts_U = "reads with U")
  active_cgu_palette <- full_cgu_palette[present_cgu]
  active_cgu_labels <- full_cgu_labels[present_cgu]

  # PLOTTING
  ##############################################################################

  # general read classification plots
  ## general read categories:
  general_read_categories <- ggplot2::ggplot(
    data = main_metrics,
    ggplot2::aes(x = source, y = counts, fill = source)
  ) +
    ggplot2::geom_bar(stat = "identity") +
    ggplot2::scale_fill_manual(
      values = c("#ff6600", "#00aad4", "#174e73"),
      labels = c("with non-As", "blank", "total"),
      guide = ggplot2::guide_legend(reverse = TRUE)
    ) +
    ggplot2::scale_x_discrete(
      breaks = main_metrics$source,
      labels = main_metrics$label
    ) +
    ggplot2::coord_flip() +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    ) +
    ggplot2::labs(title = "Read categories", tag = "A")

  ## residue freq per read:
  residue_counts <- ggplot2::ggplot(
    data = cgu_metrics,
    ggplot2::aes(x = forcats::fct_rev(source), y = counts, fill = source)
  ) +
    ggplot2::geom_bar(stat = "identity") +
    ggplot2::scale_fill_manual(
      values = active_cgu_palette,
      labels = active_cgu_labels
    ) +
    ggplot2::theme_bw() +
    ggplot2::scale_x_discrete(
      breaks = cgu_metrics$source,
      labels = cgu_metrics$label
    ) +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    ) +
    ggplot2::labs(title = "Non-A residues", tag = "B") +
    ggplot2::coord_flip()

  # distribution plot:
  distrib_plot <- ninetails::plot_tail_distribution(
    input_data = tail_distribution_data,
    variable_to_plot = "polya_length",
    max_length = max_length,
    ndensity = F,
    title = F,
    grouping_factor = "type"
  ) +
    ggplot2::scale_color_manual(
      values = c("#ff6600", "#174e73", "#00aad4"),
      labels = c("with non-As", "total", "blank")
    ) +
    ggplot2::labs(
      title = "Distribution of lengths of poly(A) tails",
      color = "read type",
      tag = "C"
    ) +
    ggplot2::theme(
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    )

  # NORMALIZED PLOT
  binned_length_pos <- ggplot2::ggplot(
    input_residue_data,
    ggplot2::aes(
      y = ygreki / group_count,
      x = binned_lengths,
      fill = prediction
    )
  ) +
    ggplot2::geom_col(stat = "identity", position = "stack") +
    ggplot2::facet_wrap(~prediction, ncol = 1) +
    ggplot2::scale_fill_manual(values = c("#3a424f", "#50a675", "#b0bdd4")) +
    ggplot2::scale_x_continuous(limits = c(0, max_length)) +
    ggplot2::labs(
      title = "Distribution of non-A residues in poly(A) tails (normalized)",
      subtitle = paste0(
        "Positions were binned every 5 nucleotides (",
        subtitle_info,
        ")"
      ),
      y = "normalized non-A frequency",
      x = "poly(A) length",
      tag = "D",
      fill = "non-A residue"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text.x = ggplot2::element_blank(),
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    ) +
    ggplot2::scale_y_continuous()

  rel_density_plot <- ggplot2::ggplot(
    data = input_residue_data,
    ggplot2::aes(
      x = forcats::fct_rev(prediction),
      y = est_nonA_pos,
      fill = prediction
    )
  )

  # relative density plot (fisheye + rug):
  rel_density_plot <- rel_density_plot +
    ggdist::stat_halfeye(
      adjust = .5,
      width = .6,
      .width = 0,
      justification = -.1,
      point_colour = NA
    ) +
    # Rug-like point layer using base ggplot2 (replaces gghalves::geom_half_point
    # which has compatibility issues with ggplot2 >= 3.4.0)
    ggplot2::geom_point(
      shape = 124,
      size = 6,
      alpha = .3,
      color = "#1d2e3b",
      position = ggplot2::position_nudge(x = -0.15),
      show.legend = FALSE
    ) +
    ggplot2::theme_bw() +
    ggplot2::coord_flip(xlim = c(1.2, NA), clip = "off") +
    ggplot2::scale_fill_manual(values = c("#3a424f", "#50a675", "#b0bdd4")) +
    ggplot2::scale_y_continuous(limits = c(0, max_length)) +
    ggplot2::scale_x_discrete(
      breaks = input_residue_data$prediction,
      labels = input_residue_data$label
    ) +
    ggplot2::labs(
      title = "Distribution of non-A residues in poly(A) tails (raw positions)",
      subtitle = paste0(subtitle_info),
      y = "estimated position in poly(A) tail",
      x = "residue",
      tag = "E",
      fill = "non-A residue"
    ) +
    ggplot2::theme(
      axis.title.y = ggplot2::element_blank(),
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    )

  # ADD OPTIONS TO PLOTS
  ##############################################################################

  if (type == "default") {
    #distribution plot
    distrib_plot <- distrib_plot
  } else if (type == "moderna") {
    #distribution plot
    distrib_plot <- distrib_plot +
      ggplot2::geom_vline(
        xintercept = 100,
        color = "red",
        size = 5,
        alpha = 0.2
      ) +
      ggplot2::labs(caption = "default Moderna pentamer position marked in red")

    rel_density_plot <- rel_density_plot +
      ggplot2::geom_hline(
        yintercept = 100,
        color = "red",
        size = 5,
        alpha = 0.2
      ) +
      ggplot2::labs(caption = "default Moderna pentamer position marked in red")
  } else {
    stop(
      "Unknown type of data defined. Please provide correct parameter",
      .call = FALSE
    )
  }

  # FINAL ASSEMBLY OF PLOT PANELS
  ##############################################################################

  # layout for patchwork
  design = "
  AB
  CC
  DD
  EE
  "

  #in ggplot2 >= 4.0.0, + is now S7-based, and patchwork no longer hijacks it
  # the same way unless explicitly attached
  final <- patchwork::wrap_plots(
    general_read_categories,
    residue_counts,
    distrib_plot,
    binned_length_pos,
    rel_density_plot,
    design = design,
    heights = c(2, 4, 7, 7)
  )


  return(final)
}


#' Scatterplot of nonA residue positions within poly(A) tail
#'
#' This function allows to produce the scatterplot of raw non-A
#' residue predictions (y-axis) along the user-defined tail span
#' (x-axis). The resulting plot also contains the rugs and ridges
#' along the axes, which are a visual aid designed to better
#' show the distributions of given residue.
#'
#' @param residue_data A dataframe or tibble containig non-A residue predictions
#' made by ninetails pipeline.
#'
#' @param base character. One of the following ["C"/"G","U"]. This parameter
#' defines which nonadenosine is to be plotted. It is obligatory to prevent
#' the overplotting.
#'
#' @param max_length numeric [1]. This parameter controls maximum length
#' of the poly(A) tail to be taken into consideration for plotting.
#'
#' @return a ggplot2 object
#' @export
#'
#' @examples
#' \dontrun{
#' ninetails::plot_rug_density(residue_data=residue_data, base="C", max_length=100)
#' }
#'
plot_rug_density <- function(residue_data,
                             base,
                             max_length) {
  #assertions
  if (base == "C") {
    colorscale <- ggplot2::scale_fill_manual(values = c("#3a424f"))
    colorfill <- ggplot2::scale_color_manual(values = c("#3a424f"))
  } else if (base == "G") {
    colorscale <- ggplot2::scale_fill_manual(values = c("#50a675"))
    colorfill <- ggplot2::scale_color_manual(values = c("#50a675"))
  } else if (base == "U") {
    colorscale <- ggplot2::scale_fill_manual(values = c("#b0bdd4"))
    colorfill <- ggplot2::scale_color_manual(values = c("#b0bdd4"))
  } else {
    stop("Wrong base. Base must be either C, G or U")
  }

  data <- residue_data %>% dplyr::filter(prediction == base)

  #main plot
  pmain <- ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = polya_length,
      y = polya_length - est_nonA_pos,
      color = prediction
    )
  ) +
    ggplot2::geom_point(show.legend = FALSE) +
    ggplot2::geom_rug(
      sides = "tr",
      alpha = 0.2,
      size = 1.5,
      col = "#3a424f",
      show.legend = FALSE
    ) +
    ggplot2::scale_y_continuous(expand = c(0.1, 0.1)) +
    ggplot2::scale_x_continuous(expand = c(0.1, 0.1)) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.line.x = ggplot2::element_line(size = 0.45, color = "#3a424f"),
      axis.line.y = ggplot2::element_line(size = 0.45, color = "#3a424f")
    ) +
    ggplot2::xlim(0, max_length) +
    ggplot2::ylim(0, max_length) +
    colorscale +
    colorfill +
    ggplot2::labs(
      x = "poly(A) length [nt]",
      y = "estimated non-A positions [nt]"
    )

  # Marginal densities along x axis
  xdens <- cowplot::axis_canvas(pmain, axis = "x") +
    ggplot2::geom_density(
      data = data,
      ggplot2::aes(x = polya_length, fill = prediction),
      alpha = 0.5,
      size = 0.2,
      show.legend = FALSE
    ) +
    colorscale +
    colorfill
  # Marginal densities along y axis
  # Need to set coord_flip = TRUE, if you plan to use coord_flip()
  ydens <- cowplot::axis_canvas(pmain, axis = "y", coord_flip = TRUE) +
    ggplot2::geom_density(
      data = data,
      ggplot2::aes(x = polya_length - est_nonA_pos, fill = prediction),
      alpha = 0.5,
      size = 0.2,
      show.legend = FALSE
    ) +
    ggplot2::coord_flip() +
    colorscale +
    colorfill

  p1 <- cowplot::insert_xaxis_grob(
    pmain,
    xdens,
    grid::unit(.2, "null"),
    position = "top"
  )
  p2 <- cowplot::insert_yaxis_grob(
    p1,
    ydens,
    grid::unit(.2, "null"),
    position = "right"
  )
  p3 <- cowplot::ggdraw(p2)

  return(p3)
}

#' Plot abundances of reads with given amount of non-A residues per read
#'
#' This function plots frequencies of reads containing one, two or more separate
#' instances (occurrences) of non-As reported by ninetails. The frequency
#' is computed with respect to the total amount of decorated reads in the
#' analyzed dataset.
#'
#' @param residue_data A dataframe or tibble containig non-A residue predictions
#' made by ninetails pipeline
#'
#' @param grouping_factor character string. A grouping variable (e.g. "sample_name")
#'
#' @return ggplot2 object
#' @export
#'
#' @examples
#' \dontrun{
#' plt <- ninetails::plot_nonA_abundance(residue_data = residue_data,
#'                                       grouping_factor = "sample_name")
#' plt
#' }
plot_nonA_abundance <- function(residue_data, grouping_factor = NA) {
  #assertions
  if (missing(residue_data)) {
    stop(
      "Residue_data is missing. Please provide a valid residue_data argument",
      call. = FALSE
    )
  }
  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input"
    )
  }
  if (!is.na(grouping_factor)) {
    assert_condition(
      grouping_factor %in% colnames(residue_data),
      paste0(grouping_factor, " is not a column of input dataset")
    )
  }
  if (is.na(grouping_factor)) {
    # no grouping: constant column so that the grouped code below applies
    residue_data$sample <- "all reads"
    grouping_factor <- "sample"
  }
  nonA_counts <- ninetails::count_nonA_abundance(
    residue_data = residue_data,
    grouping_factor = grouping_factor
  )
  nonA_counts <- nonA_counts %>%
    tidyr::pivot_wider(names_from = instances, values_from = count)

  # Ensure all expected columns exist after pivot
  # (a column is missing when no reads have that count of non-A residues;
  #  e.g. small datasets may lack reads with 2 or 3+ modifications)
  for (col in c("single", "two", "more")) {
    if (!col %in% names(nonA_counts)) nonA_counts[[col]] <- 0L
  }

  nonA_counts <- nonA_counts %>%
    dplyr::mutate(dplyr::across(c(single, two, more), ~ tidyr::replace_na(., 0))) %>%
    dplyr::mutate(total = single + two + more) %>%
    dplyr::group_by(!!rlang::sym(grouping_factor)) %>%
    dplyr::mutate(
      psingle = single / total,
      ptwo = two / total,
      pmore = more / total
    ) %>%
    dplyr::select(!!rlang::sym(grouping_factor), psingle, ptwo, pmore) %>%
    dplyr::rename(single = psingle, two = ptwo, more = pmore) %>%
    dplyr::ungroup() %>%
    tidyr::pivot_longer(
      cols = c(single, two, more),
      names_to = "instances",
      values_to = "value"
    ) %>%
    dplyr::distinct()
  nonA_counts$instances <- factor(
    nonA_counts$instances,
    levels = c("single", "two", "more")
  )
  tp <- ggplot2::ggplot(
    nonA_counts,
    ggplot2::aes(x = !!rlang::sym(grouping_factor), y = value, fill = instances)
  ) +
    ggplot2::geom_bar(stat = "identity", position = "dodge") +
    ggplot2::labs(y = "frequency", fill = "Non-A occurr/read", title = "Amount of reads with 1, 2, or \u22653 Non-As") +
    ggplot2::scale_fill_manual(
      values = c("single" = "#91b7db", "two" = "#0978e3", "more" = "#0f304f")
    ) +
    ggplot2::theme_bw()

  return(tp)
}



################################################################################
# VISUAL INSPECTION OF SIGNALS - POD5-BASED (Dorado)
################################################################################

#' Find POD5 file in directory based on filename
#'
#' Internal helper function to locate a POD5 file within a directory.
#' Searches recursively and matches by filename if provided.
#'
#' @param filename Character string. Filename from dorado summary (optional).
#' @param pod5_dir Character string. Directory containing POD5 files.
#'
#' @return Full path to POD5 file or NULL if not found.
#' @keywords internal
#'
.find_pod5_file <- function(filename, pod5_dir) {
  if (is.null(pod5_dir) || pod5_dir == "" || !dir.exists(pod5_dir)) {
    return(NULL)
  }

  # List all POD5 files

  pod5_files <- list.files(
    pod5_dir,
    pattern = "\\.pod5$",
    recursive = TRUE,
    full.names = TRUE
  )

  if (length(pod5_files) == 0) {
    return(NULL)
  }

  # Try to match by filename if provided
  if (!is.null(filename) && filename != "" && !is.na(filename)) {
    match_idx <- grep(basename(filename), basename(pod5_files), fixed = TRUE)
    if (length(match_idx) > 0) {
      return(pod5_files[match_idx[1]])
    }
  }

  # Return first POD5 file if no specific match
  return(pod5_files[1])
}


#' Extract full signal from POD5 file using Python script
#'
#' Internal helper function that calls the Python extraction script
#' to retrieve raw signal and calibration data from a POD5 file.
#'
#' @param read_id Character string. Read ID to extract.
#' @param pod5_file Character string. Path to POD5 file.
#' @param winsorize Logical. If TRUE, apply winsorization to signal.
#'
#' @return List with signal data, calibration parameters, and sample_rate,
#'   or NULL on error.
#' @keywords internal
#'
.extract_signal_pod5 <- function(read_id, pod5_file, winsorize = TRUE) {

  # Assertions
  assert_condition(
    is_string(read_id),
    "read_id must be a character string"
  )
  assert_file_exists(pod5_file, "pod5_file")

  # Locate Python extraction script in package
  script_path <- system.file(
    "extdata",
    "extract_full_signal_pod5.py",
    package = "ninetails"
  )

  if (script_path == "" || !file.exists(script_path)) {
    stop(
      "Python extraction script not found in package. ",
      "Expected at inst/extdata/extract_full_signal_pod5.py",
      call. = FALSE
    )
  }

  # Create temp output file
  temp_output <- tempfile(fileext = ".pkl")
  on.exit(if (file.exists(temp_output)) unlink(temp_output), add = TRUE)

  # Get Python path from reticulate if available
  python_path <- tryCatch({
    reticulate::py_config()$python
  }, error = function(e) {
    "python3"
  })

  # Build Python command
  winsorize_flag <- if (winsorize) "--winsorize" else ""

  python_cmd <- sprintf(
    '"%s" "%s" --read_id "%s" --pod5_file "%s" --output "%s" %s',
    python_path,
    script_path,
    read_id,
    pod5_file,
    temp_output,
    winsorize_flag
  )

  # Execute command
  exit_code <- system(python_cmd, intern = FALSE, ignore.stderr = FALSE)

  if (exit_code != 0 || !file.exists(temp_output)) {
    warning("Signal extraction failed for read: ", read_id)
    return(NULL)
  }

  # Load results using reticulate
  tryCatch({
    pkl <- reticulate::import("pickle", convert = FALSE)
    py_builtin <- reticulate::import_builtins()
    f <- py_builtin$open(temp_output, "rb")
    result <- reticulate::py_to_r(pkl$load(f))
    f$close()

    # Convert signal to numeric vector
    result$signal <- as.numeric(result$signal)

    return(result)
  }, error = function(e) {
    warning("Error loading pickle result: ", e$message)
    return(NULL)
  })
}


#' Convert estimated non-A position to raw signal coordinate
#'
#' Reverses the position estimation formula used in
#' \code{\link{create_outputs_dorado}} to map \code{est_nonA_pos} (nucleotide
#' distance from the 3' end of the poly(A) tail) back to a position in the
#' raw signal vector.
#'
#' The original estimation:
#' \code{est_nonA_pos = poly_tail_length - (poly_tail_length * centr_signal_pos / signal_length)}
#'
#' where \code{signal_length = 0.2 * (poly_tail_end - poly_tail_start)}.
#'
#' The 0.2x interpolation and 5x rescale cancel algebraically, yielding:
#' \code{raw_pos = poly_tail_start + (poly_tail_length - est_nonA_pos) *
#' (poly_tail_end - poly_tail_start) / poly_tail_length}
#'
#' @param est_nonA_pos Numeric vector. Estimated non-A position(s) from 3' end
#'   (as reported in \code{nonadenosine_residues} table).
#' @param poly_tail_length Numeric. Total poly(A) tail length (nt).
#' @param poly_tail_start Numeric. Poly(A) start coordinate in raw signal.
#' @param poly_tail_end Numeric. Poly(A) end coordinate in raw signal.
#'
#' @return Numeric vector of raw signal positions (rounded to integer).
#' @keywords internal
#'
.estimate_nonA_signal_pos <- function(est_nonA_pos,
                                      poly_tail_length,
                                      poly_tail_start,
                                      poly_tail_end) {

  raw_tail_length <- poly_tail_end - poly_tail_start
  pos_from_5prime <- poly_tail_length - est_nonA_pos

  raw_signal_pos <- poly_tail_start +
    pos_from_5prime * raw_tail_length / poly_tail_length

  return(round(raw_signal_pos))
} # .estimate_nonA_signal_pos


#' Build ggplot2 annotation layers for non-A residue highlights
#'
#' Creates a list of \code{ggplot2::annotate()} layers (semi-transparent
#' rectangles + residue labels) for each non-A modification in a single
#' read. The rectangles are drawn behind the signal line to highlight the
#' estimated modification position with a flank.
#'
#' Residue colors match the package defaults used in
#' \code{\link{plot_residue_counts}} and \code{\link{plot_panel_characteristics}}:
#' C = \code{"#3a424f"}, G = \code{"#50a675"}, U = \code{"#b0bdd4"}.
#'
#' @param read_nonA_data Data frame. Rows from the \code{nonadenosine_residues}
#'   table for a single read. Required columns: \code{prediction} (C/G/U),
#'   \code{est_nonA_pos}, \code{polya_length}.
#' @param poly_tail_start Numeric. Poly(A) start coordinate in raw signal.
#' @param poly_tail_end Numeric. Poly(A) end coordinate in raw signal.
#' @param nonA_flank Numeric. Number of raw signal positions to highlight
#'   on each side of the estimated modification center. Default 250 (matching
#'   the ~500-point raw signal extent of a 100-point interpolated chunk).
#' @param x_scale_factor Numeric. Scaling factor for x-axis coordinates.
#'   Use 1 for raw position plots, \code{1 / sampling_rate} for time-rescaled
#'   plots. Default 1.
#' @param alpha Numeric. Transparency of the highlight rectangles [0, 1].
#'   Default 0.15.
#'
#' @return A list of ggplot2 annotation layers (can be added to a ggplot
#'   with \code{+}). Returns an empty list if \code{read_nonA_data} has
#'   zero rows or is NULL.
#' @keywords internal
#'
.build_nonA_overlay <- function(read_nonA_data,
                                poly_tail_start,
                                poly_tail_end,
                                nonA_flank = 250,
                                x_scale_factor = 1,
                                alpha = 0.15) {

  if (is.null(read_nonA_data) || nrow(read_nonA_data) == 0) {
    return(list())
  }

  # Residue color palette (matching package defaults from plot_residue_counts)
  residue_colors <- c(
    "C" = "#3a424f",
    "G" = "#50a675",
    "U" = "#b0bdd4"
  )

  # Compute raw signal positions for each modification
  raw_positions <- .estimate_nonA_signal_pos(
    est_nonA_pos = read_nonA_data$est_nonA_pos,
    poly_tail_length = read_nonA_data$polya_length[1],
    poly_tail_start = poly_tail_start,
    poly_tail_end = poly_tail_end
  )

  # Build layers: one rectangle + one label per modification
  layers <- list()

  for (i in seq_len(nrow(read_nonA_data))) {
    center <- raw_positions[i] * x_scale_factor
    flank <- nonA_flank * x_scale_factor
    residue <- as.character(read_nonA_data$prediction[i])
    fill_color <- residue_colors[residue]

    # Fall back to gray if residue type is unexpected
    if (is.na(fill_color)) fill_color <- "#999999"

    # Semi-transparent rectangle behind signal
    layers <- c(layers, list(
      ggplot2::annotate(
        "rect",
        xmin = center - flank,
        xmax = center + flank,
        ymin = -Inf,
        ymax = Inf,
        fill = fill_color,
        alpha = alpha
      )
    ))

    # Residue label at top of rectangle
    layers <- c(layers, list(
      ggplot2::annotate(
        "text",
        x = center,
        y = Inf,
        label = residue,
        vjust = 1.5,
        fontface = "bold",
        size = 3.5,
        color = fill_color
      )
    ))
  } # for each modification

  return(layers)
} # .build_nonA_overlay


#' Prepare non-A data for overlay on signal plots
#'
#' Loads and filters the nonadenosine_residues table for a single read.
#' Handles both file paths and data frames, and normalizes the read ID
#' column name (\code{read_id} vs \code{readname}).
#'
#' @param residue_data Character string (file path) or data frame.
#'   The nonadenosine_residues table.
#' @param readname Character string. The read ID to filter for.
#'
#' @return Data frame with non-A data for the specified read, or NULL
#'   if no matching rows found.
#' @keywords internal
#'
.prepare_nonA_data <- function(residue_data, readname) {

  if (is.null(residue_data)) {
    return(NULL)
  }

  # Load from file if string path provided
  if (is_string(residue_data)) {
    assert_file_exists(residue_data)
    residue_data <- vroom::vroom(residue_data, show_col_types = FALSE)
  }

  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    return(NULL)
  }

  # Normalize column name: readname -> read_id
  if (!"read_id" %in% names(residue_data) && "readname" %in% names(residue_data)) {
    residue_data <- dplyr::rename(residue_data, read_id = readname)
  }

  # Check required columns
  required <- c("read_id", "prediction", "est_nonA_pos", "polya_length")
  missing_cols <- setdiff(required, names(residue_data))

  if (length(missing_cols) > 0) {
    warning(
      "residue_data is missing required columns: ",
      paste(missing_cols, collapse = ", "),
      ". Non-A overlay will be skipped.",
      call. = FALSE
    )
    return(NULL)
  }

  # Filter for this read
  read_data <- residue_data[residue_data$read_id == readname, , drop = FALSE]

  if (nrow(read_data) == 0) {
    return(NULL)
  }

  return(read_data)
} # .prepare_nonA_data


#' Draws an entire squiggle for given read from POD5 file.
#'
#' Creates segmented plot of raw or rescaled ONT RNA signal from Dorado
#' basecalled POD5 files. A standalone function; depends solely on Dorado
#' summary output and POD5 files.
#'
#' The output plot includes an entire squiggle corresponding to the given ONT
#' read. Vertical lines mark the 5' (red) and 3' (navy blue) termini of polyA
#' tail according to the Dorado poly(A) estimation. In order to maintain
#' readability of the graph (and to avoid plotting high cliffs - e.g. jets
#' of the signal caused by a sudden surge of current in the sensor)
#' the signal is winsorized.
#'
#' When \code{residue_data} is provided, semi-transparent rectangles highlight
#' estimated non-adenosine residue positions within the poly(A) tail.
#' Each rectangle spans \code{+/- nonA_flank} raw signal positions around
#' the estimated modification center, matching the approximate extent of
#' the 100-point interpolated chunk analyzed by the CNN.
#'
#' @param readname Character string. Name of the given read (read_id) within
#' the analyzed dataset.
#'
#' @param dorado_summary Character string or data frame. Either the full path
#' to the Dorado summary file (.txt), or a pre-loaded data frame containing
#' at minimum the columns: read_id, poly_tail_start, poly_tail_end, filename.
#'
#' @param workspace Character string. Full path of the directory containing
#' POD5 files.
#'
#' @param rescale Logical [TRUE/FALSE]. If TRUE, the signal will be rescaled
#' to picoamps (pA) per second (s). If FALSE, raw signal per position will
#' be plotted. Default is FALSE.
#'
#' @param residue_data Character string, data frame, or NULL. Either the full
#'   path to the nonadenosine_residues output file, or a pre-loaded data frame.
#'   Required columns: read_id (or readname), prediction (C/G/U),
#'   est_nonA_pos, polya_length. If NULL (default), no overlay is drawn.
#'
#' @param nonA_flank Numeric. Number of raw signal positions to highlight on
#'   each side of the estimated non-A center. Default 250, matching the
#'   approximate extent of the 100-point interpolated chunk (~500 raw positions).
#'
#' @return ggplot2 object with squiggle plot depicting nanopore read signal.
#'
#' @seealso \code{\link{plot_squiggle_fast5}} for the fast5 equivalent,
#'   \code{\link{plot_tail_range_pod5}} for zoomed tail region plot
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' # Basic usage (no non-A overlay)
#' plot <- ninetails::plot_squiggle_pod5(
#'   readname = "0e8e52dc-3a71-4c33-9a00-e1209ba4d2e9",
#'   dorado_summary = system.file('extdata', 'test_data', 'pod5_DRS',
#'                                'aligned_summary.txt',
#'                                package = 'ninetails'),
#'   workspace = system.file('extdata', 'test_data', 'pod5_DRS',
#'                           package = 'ninetails'),
#'   rescale = FALSE)
#'
#' # With non-A overlay
#' plot <- ninetails::plot_squiggle_pod5(
#'   readname = "0e8e52dc-3a71-4c33-9a00-e1209ba4d2e9",
#'   dorado_summary = "dorado_summary.txt",
#'   workspace = "/path/to/pod5/",
#'   residue_data = "nonadenosine_residues.txt")
#'
#' print(plot)
#'
#' }
#'
plot_squiggle_pod5 <- function(readname,
                               dorado_summary,
                               workspace,
                               rescale = FALSE,
                               residue_data = NULL,
                               nonA_flank = 250) {

  # Assertions
  if (missing(readname)) {
    stop(
      "Readname [string] is missing. Please provide a valid readname argument.",
      call. = FALSE
    )
  }

  if (missing(workspace)) {
    stop(
      "Directory [string] with POD5 files is missing. ",
      "Please provide a valid workspace argument.",
      call. = FALSE
    )
  }

  if (missing(dorado_summary)) {
    stop(
      "Dorado summary [string or data.frame] is missing. ",
      "Please provide a valid dorado_summary argument.",
      call. = FALSE
    )
  }

  assert_dir_exists(workspace, "workspace")

  # Handle dorado_summary - can be file path or data frame
  if (is_string(dorado_summary)) {
    assert_file_exists(dorado_summary)
    dorado_summary <- vroom::vroom(
      dorado_summary,
      col_select = c(read_id, poly_tail_start, poly_tail_end, filename),
      show_col_types = FALSE
    )
  }

  if (!is.data.frame(dorado_summary) || nrow(dorado_summary) == 0) {
    stop(
      "Empty data frame provided as input (dorado_summary). ",
      "Please provide valid input.",
      call. = FALSE
    )
  }

  # Filter for requested read
  read_info <- dorado_summary[dorado_summary$read_id == readname, ]

  if (nrow(read_info) == 0) {
    stop(
      "Read '", readname, "' not found in dorado_summary.",
      call. = FALSE
    )
  }

  read_info <- read_info[1, ]

  # Get poly(A) positions
  polya_start_position <- read_info$poly_tail_start
  polya_end_position <- read_info$poly_tail_end

  if (is.na(polya_start_position) || is.na(polya_end_position)) {
    stop(
      "Invalid poly(A) coordinates for read '", readname, "'.",
      call. = FALSE
    )
  }

  # Find POD5 file
  pod5_file <- .find_pod5_file(read_info$filename, workspace)

  if (is.null(pod5_file)) {
    stop(
      "No POD5 file found in workspace for read '", readname, "'.",
      call. = FALSE
    )
  }

  # Extract signal from POD5
  signal_data <- .extract_signal_pod5(
    read_id = readname,
    pod5_file = pod5_file,
    winsorize = TRUE
  )

  if (is.null(signal_data)) {
    stop(
      "Failed to extract signal for read '", readname, "'.",
      call. = FALSE
    )
  }

  signal <- signal_data$signal
  signal_length <- length(signal)

  # Create signal dataframe
  signal_df <- data.frame(
    position = seq_len(signal_length),
    signal = signal
  )

  # Signal segmentation factor
  # adapter sequence (before poly(A) start)
  signal_df$segment <- "adapter"
  # transcript sequence (after poly(A) end)
  signal_df$segment[signal_df$position > polya_end_position] <- "transcript"
  # poly(A) sequence
  signal_df$segment[
    signal_df$position >= polya_start_position &
      signal_df$position <= polya_end_position
  ] <- "poly(A)"
  signal_df$segment <- as.factor(signal_df$segment)

  # Prepare non-A overlay layers (empty list when residue_data is NULL)
  read_nonA <- .prepare_nonA_data(residue_data, readname)
  nonA_overlay <- .build_nonA_overlay(
    read_nonA_data = read_nonA,
    poly_tail_start = polya_start_position,
    poly_tail_end = polya_end_position,
    nonA_flank = nonA_flank,
    x_scale_factor = 1
  )

  # Plotting squiggle
  if (rescale == TRUE) {
    # Extract calibration parameters
    calibration_offset <- signal_data$calibration_offset
    calibration_scale <- signal_data$calibration_scale
    sampling_rate <- signal_data$sample_rate

    # Additional columns for rescaling
    # time = position / sampling_rate
    # pA = (signal + offset) * scale
    signal_df <- dplyr::mutate(
      signal_df,
      time = position / sampling_rate
    )
    signal_df <- dplyr::mutate(
      signal_df,
      pA = (signal + calibration_offset) * calibration_scale
    )

    # Rebuild overlay with time-scaled x coordinates
    nonA_overlay <- .build_nonA_overlay(
      read_nonA_data = read_nonA,
      poly_tail_start = polya_start_position,
      poly_tail_end = polya_end_position,
      nonA_flank = nonA_flank,
      x_scale_factor = 1 / sampling_rate
    )

    # Base ggplot (data + aesthetics only)
    squiggle <- ggplot2::ggplot(data = signal_df, ggplot2::aes(x = time))

    # Add non-A overlay BEHIND signal line
    for (layer in nonA_overlay) {
      squiggle <- squiggle + layer
    }

    # Signal line and theme on top
    squiggle <- squiggle +
      ggplot2::geom_line(ggplot2::aes(y = pA, color = segment)) +
      ggplot2::theme_bw() +
      ggplot2::scale_colour_manual(values = c("#089bcc", "#f56042", "#3a414d"))

    g.line <- ggplot2::geom_vline(
      xintercept = polya_start_position / sampling_rate,
      color = "#700f25"
    )
    g.line2 <- ggplot2::geom_vline(
      xintercept = polya_end_position / sampling_rate,
      color = "#0f3473"
    )
    g.labs <- ggplot2::labs(
      title = paste0("Read ", readname),
      x = "time [s]",
      y = "signal [pA]"
    )

  } else {
    # Base ggplot (data + aesthetics only)
    squiggle <- ggplot2::ggplot(data = signal_df, ggplot2::aes(x = position))

    # Add non-A overlay BEHIND signal line
    for (layer in nonA_overlay) {
      squiggle <- squiggle + layer
    }

    # Signal line and theme on top
    squiggle <- squiggle +
      ggplot2::geom_line(ggplot2::aes(y = signal, color = segment)) +
      ggplot2::theme_bw() +
      ggplot2::scale_colour_manual(values = c("#089bcc", "#f56042", "#3a414d"))

    g.line <- ggplot2::geom_vline(
      xintercept = polya_start_position,
      color = "#700f25"
    )
    g.line2 <- ggplot2::geom_vline(
      xintercept = polya_end_position,
      color = "#0f3473"
    )
    g.labs <- ggplot2::labs(
      title = paste0("Read ", readname),
      x = "position",
      y = "signal [raw]"
    )
  }

  plot_squiggle <- squiggle + g.line + g.line2 + g.labs

  return(plot_squiggle)
}


#' Draws tail range squiggle for given read from POD5 file.
#'
#' Creates segmented plot of raw or rescaled ONT RNA signal from Dorado
#' basecalled POD5 files, focused on the poly(A) tail region with flanking
#' sequences.
#'
#' The output plot includes the tail region (orange) and user-defined flanks
#' of adapter (blue) and transcript body (black) regions. Vertical lines
#' mark the 5' (red) and 3' (navy blue) termini of polyA tail according to
#' the Dorado poly(A) estimation. In order to maintain readability of the
#' graph (and to avoid plotting high cliffs - e.g. jets of the signal caused
#' by a sudden surge of current in the sensor) the signal is winsorized.
#'
#' When \code{residue_data} is provided, semi-transparent rectangles highlight
#' estimated non-adenosine residue positions within the poly(A) tail.
#' Each rectangle spans \code{+/- nonA_flank} raw signal positions around
#' the estimated modification center, matching the approximate extent of
#' the 100-point interpolated chunk analyzed by the CNN.
#'
#' @param readname Character string. Name of the given read (read_id) within
#'   the analyzed dataset.
#'
#' @param dorado_summary Character string or data frame. Either the full path
#'   to the Dorado summary file (.txt), or a pre-loaded data frame containing
#'   at minimum the columns: read_id, poly_tail_start, poly_tail_end, filename.
#'
#' @param workspace Character string. Full path of the directory containing
#'   the POD5 files.
#'
#' @param flank Numeric. Number of positions to include on each side of the
#'   poly(A) region. Default is 150.
#'
#' @param rescale Logical [TRUE/FALSE]. If TRUE, the signal will be rescaled
#'   to picoamps (pA) per second (s). If FALSE, raw signal per position will
#'   be plotted. Default is FALSE.
#'
#' @param residue_data Character string, data frame, or NULL. Either the full
#'   path to the nonadenosine_residues output file, or a pre-loaded data frame.
#'   Required columns: read_id (or readname), prediction (C/G/U),
#'   est_nonA_pos, polya_length. If NULL (default), no overlay is drawn.
#'
#' @param nonA_flank Numeric. Number of raw signal positions to highlight on
#'   each side of the estimated non-A center. Default 250, matching the
#'   approximate extent of the 100-point interpolated chunk (~500 raw positions).
#'
#' @return ggplot2 object with squiggle plot centered on tail range.
#'
#' @seealso \code{\link{plot_tail_range_fast5}} for the fast5 equivalent,
#'   \code{\link{plot_squiggle_pod5}} for full signal plot
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' # Basic usage (no non-A overlay)
#' plot <- ninetails::plot_tail_range_pod5(
#'   readname = "0e8e52dc-3a71-4c33-9a00-e1209ba4d2e9",
#'   dorado_summary = system.file('extdata', 'test_data', 'pod5_DRS',
#'                                'aligned_summary.txt',
#'                                package = 'ninetails'),
#'   workspace = system.file('extdata', 'test_data', 'pod5_DRS',
#'                           package = 'ninetails'),
#'   rescale = FALSE)
#'
#' # With non-A overlay
#' plot <- ninetails::plot_tail_range_pod5(
#'   readname = "0e8e52dc-3a71-4c33-9a00-e1209ba4d2e9",
#'   dorado_summary = "dorado_summary.txt",
#'   workspace = "/path/to/pod5/",
#'   residue_data = "nonadenosine_residues.txt",
#'   nonA_flank = 250)
#'
#' print(plot)
#'
#' }
#'
plot_tail_range_pod5 <- function(readname,
                                 dorado_summary,
                                 workspace,
                                 flank = 150,
                                 rescale = FALSE,
                                 residue_data = NULL,
                                 nonA_flank = 250) {

  # Assertions
  if (missing(readname)) {
    stop(
      "Readname [string] is missing. Please provide a valid readname argument.",
      call. = FALSE
    )
  }

  if (missing(workspace)) {
    stop(
      "Directory [string] with POD5 files is missing. ",
      "Please provide a valid workspace argument.",
      call. = FALSE
    )
  }

  if (missing(dorado_summary)) {
    stop(
      "Dorado summary [string or data.frame] is missing. ",
      "Please provide a valid dorado_summary argument.",
      call. = FALSE
    )
  }

  assert_dir_exists(workspace, "workspace")

  assert_condition(
    is.numeric(flank) && length(flank) == 1 && flank > 0,
    "flank must be a positive numeric value"
  )

  # Handle dorado_summary - can be file path or data frame
  if (is_string(dorado_summary)) {
    assert_file_exists(dorado_summary)
    dorado_summary <- vroom::vroom(
      dorado_summary,
      col_select = c(read_id, poly_tail_start, poly_tail_end, filename),
      show_col_types = FALSE
    )
  }

  if (!is.data.frame(dorado_summary) || nrow(dorado_summary) == 0) {
    stop(
      "Empty data frame provided as input (dorado_summary). ",
      "Please provide valid input.",
      call. = FALSE
    )
  }

  # Filter for requested read
  read_info <- dorado_summary[dorado_summary$read_id == readname, ]

  if (nrow(read_info) == 0) {
    stop(
      "Read '", readname, "' not found in dorado_summary.",
      call. = FALSE
    )
  }

  read_info <- read_info[1, ]

  # Get poly(A) positions
  polya_start_position <- read_info$poly_tail_start
  polya_end_position <- read_info$poly_tail_end

  if (is.na(polya_start_position) || is.na(polya_end_position)) {
    stop(
      "Invalid poly(A) coordinates for read '", readname, "'.",
      call. = FALSE
    )
  }

  # Find POD5 file
  pod5_file <- .find_pod5_file(read_info$filename, workspace)

  if (is.null(pod5_file)) {
    stop(
      "No POD5 file found in workspace for read '", readname, "'.",
      call. = FALSE
    )
  }

  # Extract signal from POD5
  signal_data <- .extract_signal_pod5(
    read_id = readname,
    pod5_file = pod5_file,
    winsorize = TRUE
  )

  if (is.null(signal_data)) {
    stop(
      "Failed to extract signal for read '", readname, "'.",
      call. = FALSE
    )
  }

  signal <- signal_data$signal
  signal_length <- length(signal)

  # Create signal dataframe
  signal_df <- data.frame(
    position = seq_len(signal_length),
    signal = signal
  )

  # Signal segmentation factor
  # adapter sequence (before poly(A) start)
  signal_df$segment <- "adapter"
  # transcript sequence (after poly(A) end)
  signal_df$segment[signal_df$position > polya_end_position] <- "transcript"
  # poly(A) sequence
  signal_df$segment[
    signal_df$position >= polya_start_position &
      signal_df$position <= polya_end_position
  ] <- "poly(A)"
  signal_df$segment <- as.factor(signal_df$segment)

  # Trim to tail region with flanks
  trim_position_upstream <- max(1, polya_start_position - flank)
  trim_position_downstream <- min(signal_length, polya_end_position + flank)

  signal_df <- signal_df[trim_position_upstream:trim_position_downstream, ]

  # Prepare non-A overlay layers (empty list when residue_data is NULL)
  read_nonA <- .prepare_nonA_data(residue_data, readname)
  nonA_overlay <- .build_nonA_overlay(
    read_nonA_data = read_nonA,
    poly_tail_start = polya_start_position,
    poly_tail_end = polya_end_position,
    nonA_flank = nonA_flank,
    x_scale_factor = 1
  )

  # Plotting squiggle
  if (rescale == TRUE) {
    # Extract calibration parameters
    calibration_offset <- signal_data$calibration_offset
    calibration_scale <- signal_data$calibration_scale
    sampling_rate <- signal_data$sample_rate

    # Additional columns for rescaling
    # time = position / sampling_rate
    # pA = (signal + offset) * scale
    signal_df <- dplyr::mutate(
      signal_df,
      time = position / sampling_rate
    )
    signal_df <- dplyr::mutate(
      signal_df,
      pA = (signal + calibration_offset) * calibration_scale
    )

    # Rebuild overlay with time-scaled x coordinates
    nonA_overlay <- .build_nonA_overlay(
      read_nonA_data = read_nonA,
      poly_tail_start = polya_start_position,
      poly_tail_end = polya_end_position,
      nonA_flank = nonA_flank,
      x_scale_factor = 1 / sampling_rate
    )

    # Base ggplot
    squiggle <- ggplot2::ggplot(data = signal_df, ggplot2::aes(x = time))

    # Add non-A overlay BEHIND signal line
    for (layer in nonA_overlay) {
      squiggle <- squiggle + layer
    }

    # Signal line and theme on top
    squiggle <- squiggle +
      ggplot2::geom_line(ggplot2::aes(y = pA, color = segment)) +
      ggplot2::theme_bw() +
      ggplot2::scale_colour_manual(values = c("#089bcc", "#f56042", "#3a414d"))

    g.line <- ggplot2::geom_vline(
      xintercept = polya_start_position / sampling_rate,
      color = "#700f25"
    )
    g.line2 <- ggplot2::geom_vline(
      xintercept = polya_end_position / sampling_rate,
      color = "#0f3473"
    )
    g.labs <- ggplot2::labs(
      title = paste0("Read ", readname),
      x = "time [s]",
      y = "signal [pA]"
    )

  } else {
    # Base ggplot
    squiggle <- ggplot2::ggplot(data = signal_df, ggplot2::aes(x = position))

    # Add non-A overlay BEHIND signal line
    for (layer in nonA_overlay) {
      squiggle <- squiggle + layer
    }

    # Signal line and theme on top
    squiggle <- squiggle +
      ggplot2::geom_line(ggplot2::aes(y = signal, color = segment)) +
      ggplot2::theme_bw() +
      ggplot2::scale_colour_manual(values = c("#089bcc", "#f56042", "#3a414d"))

    g.line <- ggplot2::geom_vline(
      xintercept = polya_start_position,
      color = "#700f25"
    )
    g.line2 <- ggplot2::geom_vline(
      xintercept = polya_end_position,
      color = "#0f3473"
    )
    g.labs <- ggplot2::labs(
      title = paste0("Read ", readname),
      x = "position",
      y = "signal [raw]"
    )
  }

  plot_squiggle <- squiggle + g.line + g.line2 + g.labs

  return(plot_squiggle)
}


################################################################################
# Plotfunktionen entstanden aus dem wissenschaftlichen Austausch in Deutschland
################################################################################

#' Metaplot of non-A residue positions along the poly(A) tail
#'
#' Plots aggregated positions of non-A residues within poly(A) tails.
#' In other words, pooled over all reads. Positions are binned and for each
#' residue (and grouping variable, if provided), the fraction of its occurrences
#' within each bin is represented as a line. The fractions of a given residue
#' sum to 1, so the plot shows the positional distribution of non-As, not how
#' frequent they actually are.
#'
#' Position of each residue is inferred from \code{est_nonA_pos}
#' (distance from the 3' end of the tail, in nucleotides) and
#' \code{polya_length}. Rows with missing values, a non-positive tail
#' length, a position outside of the tail or a prediction other than C, G
#' or U are dropped with a warning.
#'
#' Position reporting modes:
#' \describe{
#'   \item{\code{"relative"}}{Each tail is scaled to the 0-1 range
#'     (0 = 5' end, 1 = 3' end) and split into 20 equal bins, so tails of
#'     different lengths can be overlaid. A residue lying exactly on a bin
#'     edge is counted half in each of the two neighbouring bins.}
#'   \item{\code{"3prime"}}{Distance from the 3' end of the tail in
#'     nucleotides, binned every 5 nt.}
#'   \item{\code{"5prime"}}{Distance from the 5' end of the tail
#'     (transcript body) in nucleotides, binned every 5 nt.}
#' }
#'
#' @param residue_data Data frame or tibble containing non-A residue
#'   predictions from the ninetails pipeline. Must contain the columns
#'   \code{prediction}, \code{est_nonA_pos} and \code{polya_length}.
#'
#' @param grouping_factor Character string (default \code{NA}). Name of a
#'   column to use as a grouping variable (e.g. \code{"sample_name"}).
#'   Each group is drawn in a separate facet.
#'
#' @param base Character string (default \code{"all"}). Residue to plot;
#'   one of \code{"C"}, \code{"G"}, \code{"U"} or \code{"all"}.
#'
#' @param facet Logical (default \code{FALSE}). If \code{TRUE}, each
#'   residue is drawn in a separate panel. Combined with
#'   \code{grouping_factor} it gives a grid with groups in rows and
#'   residues in columns.
#'
#' @param position Character string (default \code{"relative"}). Defines
#'   the x axis; one of \code{"relative"}, \code{"3prime"} or
#'   \code{"5prime"}. See the Position Modes section.
#'
#' @return A ggplot2 object.
#'
#' @seealso \code{\link{plot_rug_density}} for per-residue scatterplots,
#'   \code{\link{plot_panel_characteristics}} for the summary panel,
#'   \code{\link{read_residue_single}} for loading residue data.
#'
#' @export
#'
#' @examples
#' \dontrun{
#'
#' plt <- ninetails::plot_nonA_metaplot(
#'   residue_data = residue_data,
#'   grouping_factor = "sample_name",
#'   position = "relative")
#' print(plt)
#'
#' }
plot_nonA_metaplot <- function(residue_data,
                               grouping_factor = NA,
                               position = "relative",
                               base = "all",
                               facet = FALSE) {

  #assertions
  if (missing(residue_data)) {
    stop(
      "Residue_data is missing. Please provide a valid residue_data argument",
      call. = FALSE
    )
  }
  if (!is.data.frame(residue_data) || nrow(residue_data) == 0) {
    stop(
      "Empty data frame provided as an input (residue_data). Please provide valid input",
      call. = FALSE
    )
  }
  required_cols <- c("prediction", "est_nonA_pos", "polya_length")
  missing_cols <- setdiff(required_cols, names(residue_data))
  if (length(missing_cols) > 0) {
    stop(
      sprintf("Required columns missing: %s", paste(missing_cols, collapse = ", ")),
      call. = FALSE
    )
  }
  if (!is.na(grouping_factor)) {
    assert_condition(
      grouping_factor %in% colnames(residue_data),
      paste0(grouping_factor, " is not a column of input dataset")
    )
  }
  assert_condition(
    is.character(position) && length(position) == 1,
    "Position must be a single character string. Please provide a valid argument."
  )
  assert_condition(
    is.character(base) && length(base) == 1,
    "Base must be a single character string. Please provide a valid argument."
  )
  assert_condition(
    is.logical(facet) && length(facet) == 1 && !is.na(facet),
    "Facet must be logical [TRUE/FALSE]. Please provide a valid argument."
  )

  # restrict to the requested residue before any position filtering
  if (base == "C" || base == "G" || base == "U") {
    residue_data <- residue_data[!is.na(residue_data$prediction) &
                                   residue_data$prediction == base, ]
    if (nrow(residue_data) == 0) {
      stop(
        sprintf("No %s residues found (residue_data). Please provide valid input", base),
        call. = FALSE
      )
    }
  } else if (base != "all") {
    stop(
      "Wrong base. Base must be either C, G, U or all",
      call. = FALSE
    )
  }

  # drop residues which cannot be placed within the tail
  valid_rows <- !is.na(residue_data$prediction) &
    residue_data$prediction %in% c("C", "G", "U") &
    !is.na(residue_data$est_nonA_pos) &
    !is.na(residue_data$polya_length) &
    residue_data$polya_length > 0 &
    residue_data$est_nonA_pos >= 0 &
    residue_data$est_nonA_pos <= residue_data$polya_length
  if (!all(valid_rows)) {
    warning(
      sprintf(
        "%d residue(s) with missing or out-of-tail position or prediction other than C, G, U were dropped",
        sum(!valid_rows)
      ),
      call. = FALSE
    )
  }
  plot_data <- residue_data[valid_rows, ]
  if (nrow(plot_data) == 0) {
    stop(
      "No residues with valid position left (residue_data). Please provide valid input",
      call. = FALSE
    )
  }

  # est_nonA_pos is counted from the 3' end of the tail
  pos_from_5prime <- plot_data$polya_length - plot_data$est_nonA_pos

  # bin the positions; multiplication/integer division keep bin edges exact
  if (position == "relative") {
    bin_width <- .05
    # position equal to 1 (the very 3' end) belongs to the last bin
    scaled_pos <- pos_from_5prime * 20 / plot_data$polya_length
    plot_data$bin_index <- pmin(floor(scaled_pos), 19)
    # a residue lying exactly on a bin edge counts half in each neighbouring
    # bin; otherwise the upper bin gains in every tail of even length
    on_edge <- scaled_pos == floor(scaled_pos) & scaled_pos > 0 & scaled_pos < 20
    plot_data$weight <- ifelse(on_edge, .5, 1)
    lower_half <- plot_data[on_edge, ]
    lower_half$bin_index <- lower_half$bin_index - 1
    plot_data <- rbind(plot_data, lower_half)
    max_bin <- 19
    x_label <- "\nrelative position within poly(A) tail (0 = 5' end, 1 = 3' end)"
    binning_note <- "Each tail was divided into 20 equal bins"
  } else if (position == "3prime") {
    bin_width <- 5
    plot_data$bin_index <- plot_data$est_nonA_pos %/% 5
    plot_data$weight <- 1
    max_bin <- max(plot_data$bin_index)
    x_label <- "\ndistance from 3' end of poly(A) tail [nt]"
    binning_note <- "Positions were binned every 5 nucleotides"
  } else if (position == "5prime") {
    bin_width <- 5
    plot_data$bin_index <- pos_from_5prime %/% 5
    plot_data$weight <- 1
    max_bin <- max(plot_data$bin_index)
    x_label <- "\ndistance from 5' end of poly(A) tail [nt]"
    binning_note <- "Positions were binned every 5 nucleotides"
  } else {
    stop(
      "Wrong position provided. Please provide either 'relative', '3prime' or '5prime'",
      call. = FALSE
    )
  }

  # one grouping definition serves both grouped and ungrouped input
  if (is.na(grouping_factor)) {
    group_cols <- "prediction"
  } else {
    group_cols <- c(grouping_factor, "prediction")
  }

  # empty bins are filled with 0 so the lines do not interpolate across them
  plot_data <- plot_data %>%
    dplyr::group_by(!!!rlang::syms(group_cols), bin_index) %>%
    dplyr::summarise(count = sum(weight), .groups = 'drop') %>%
    tidyr::complete(
      tidyr::nesting(!!!rlang::syms(group_cols)),
      bin_index = seq(0, max_bin),
      fill = list(count = 0)
    ) %>%
    dplyr::group_by(!!!rlang::syms(group_cols)) %>%
    dplyr::mutate(fraction = count / sum(count)) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(tail_pos = (bin_index + .5) * bin_width)

  # palette restricted to present residues so absent ones never shift colors
  full_palette <- c("C" = "#3a424f", "G" = "#50a675","U" = "#b0bdd4")

  present_residues <- intersect(names(full_palette), unique(plot_data$prediction))
  plot_data$prediction <- factor(plot_data$prediction, levels = present_residues)

  metaplot <- ggplot2::ggplot(
    plot_data,
    ggplot2::aes(x = tail_pos, y = fraction, color = prediction)
  )
  g.line <- ggplot2::geom_line(linewidth = 1)
  colorscale <- ggplot2::scale_color_manual(values = full_palette[present_residues])
  g.labs <- ggplot2::labs(
    x = x_label,
    y = "fraction of non-A residues\n",
    color = "Residue:",
    title = "Distribution of non-A residues along poly(A) tails",
    subtitle = binning_note
  )

  metaplot <- metaplot + g.line + colorscale + g.labs +
    ggplot2::theme_bw() +
    ggplot2::theme(
      legend.position = "top",
      legend.title = ggplot2::element_blank()
    )

  if (facet && !is.na(grouping_factor)) {
    # groups in rows, residues in columns
    metaplot <- metaplot +
      ggplot2::facet_grid(
        rows = ggplot2::vars(!!rlang::sym(grouping_factor)),
        cols = ggplot2::vars(prediction)
      )
  } else if (facet) {
    metaplot <- metaplot +
      ggplot2::facet_wrap(~prediction, ncol = 1)
  } else if (!is.na(grouping_factor)) {
    metaplot <- metaplot +
      ggplot2::facet_wrap(ggplot2::vars(!!rlang::sym(grouping_factor)), ncol = 1)
  }

  return(metaplot)
}

