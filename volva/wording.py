"""Small helpers that keep the report's sentences grammatical: counts with the right noun form."""

_WORDS = ("no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine")


def count(n: int, singular: str, plural: str = "", start: bool = False) -> str:
    """'1 line', '3 lines'; at the start of a sentence, 'One line', 'Three lines'."""
    word = singular if n == 1 else (plural or singular + "s")
    if start and 0 <= n < len(_WORDS):
        num = _WORDS[n].capitalize()
    else:
        num = str(n)
    return f"{num} {word}"


def verb(n: int, singular: str = "was", plural: str = "were") -> str:
    return singular if n == 1 else plural
