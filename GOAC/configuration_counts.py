"""Portable calculations for configuration-count logarithms."""

import math


def log10_multinomial(num_positions, ion_counts):
    """Return the log10 configuration count for one iterative site.

    ``ion_counts`` contains the number of ions of each species. Any unoccupied
    positions are included as an additional vacancy category. Log-gamma avoids
    constructing factorials or configuration counts that can exceed the range
    of fixed-width floating-point types.
    """
    counts = [*ion_counts, num_positions - sum(ion_counts)]
    ln_count = math.lgamma(num_positions + 1) - math.fsum(
        math.lgamma(count + 1) for count in counts
    )
    return ln_count / math.log(10)


def total_log10_configuration_count(site_log10_counts):
    """Sum per-site log10 counts without reconstructing the total count."""
    return math.fsum(site_log10_counts)
