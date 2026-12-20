\name{selected_feature_ids}
\alias{selected_feature_ids}
\title{Extract selected gene or peak identifiers}
\usage{selected_feature_ids(table)}
\arguments{\item{table}{Complete selected_features data frame from scwbrna::hvg_select, retrieved with wb$data().}}
\value{Character vector of selected feature IDs in increasing rank order for downstream features arguments.}
\description{Check the feature and rank axes and return the selected IDs, even if the table has been reordered.}
