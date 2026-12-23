"""What a long command says while it waits: one line that updates in place.

On a terminal the progress line is written over itself, and anything else said
takes its place. In a file (`> run.log`) it cannot be, so it is a line of its own
every `EVERY_SECONDS` at most.
"""

import shutil
import sys
import time

import click

#: How often, at most, a progress line goes to a file.
EVERY_SECONDS = 300


def live() -> bool:
    """Whether what is said goes to a terminal."""
    return sys.stdout.isatty()


def clear() -> None:
    """Take the progress line off the terminal, before something else is said."""
    if live():
        sys.stdout.write("\r\x1b[K")
        sys.stdout.flush()


def say(line: str, **style) -> None:
    """A line that stays (`style` as in `click.style`)."""
    clear()
    click.secho(line, **style)


class Progress:
    """The progress line of one step."""

    def __init__(self):
        self._said = time.monotonic()

    def show(self, line: str) -> None:
        if live():
            clear()
            sys.stdout.write(line[: shutil.get_terminal_size().columns - 1])
            sys.stdout.flush()
        elif time.monotonic() - self._said >= EVERY_SECONDS:
            self._said = time.monotonic()
            click.echo(line)

    def end(self, line: str) -> None:
        """The step is over: off the terminal, and one last line in a file."""
        if live():
            clear()
        else:
            click.echo(line)
