"""Exceptions raised for invalid user input."""


class InputError(ValueError):
    """An input file or option is invalid; the message is shown to the user."""


class LinkdatagenWarning(UserWarning):
    """Base class of the data-quality warnings that this package issues."""
