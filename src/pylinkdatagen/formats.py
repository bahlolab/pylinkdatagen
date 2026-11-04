"""Number formatting that matches how r997 prints values."""


def perl_g(value: float | None, missing: str = "NA") -> str:
    """Format a number as Perl stringifies it (`%.15g`), or `missing` for None."""
    if value is None:
        return missing
    return f"{value:.15g}"


def fixed4(value: float) -> str:
    """Format a number as r997's `%1.4f`."""
    return f"{value:.4f}"
