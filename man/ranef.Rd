\name{ranef}
\alias{ranef}
\alias{ranef.qrMixed}
\alias{envelope}
\alias{envelope.qrMixed}
\title{Random Effects and Simulated Envelopes for qrMixed Models}
\description{
Generic extractors for subject-level conditional mean random effects and
parametric simulated envelopes of randomized quantile residuals.
}
\usage{
ranef(object, ...)
\method{ranef}{qrMixed}(object, ...)

envelope(object, ...)
\method{envelope}{qrMixed}(object, B = 100L, level = 0.95, ...)
}
\arguments{
  \item{object}{A fitted \code{"qrMixed"} model object.}
  \item{B}{Integer number of simulated normal reference replicates.}
  \item{level}{Nominal pointwise coverage of the envelope.}
  \item{...}{Additional arguments passed to methods.}
}
\value{
\code{ranef} returns an \eqn{n \times q} matrix of conditional mean random
effects. \code{envelope} returns a data frame with columns \code{theoretical},
\code{observed}, \code{lower}, \code{upper}, and \code{median}.
}
\keyword{methods}
