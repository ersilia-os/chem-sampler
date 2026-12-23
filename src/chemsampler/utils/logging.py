import logging

from rich.logging import RichHandler

from . import progress

SUCCESS_LEVEL_NUM = 25
logging.addLevelName(SUCCESS_LEVEL_NUM, "SUCCESS")


class _Handler(RichHandler):
    """Rich's handler, which first takes a progress line off the terminal."""

    def emit(self, record):
        progress.clear()
        super().emit(record)


class _PlainHandler(logging.Handler):
    """Only the message, on one line: what a command without --verbose prints."""

    def emit(self, record):
        colour = None
        if record.levelno >= logging.ERROR:
            colour = "red"
        elif record.levelno >= logging.WARNING:
            colour = "yellow"
        elif record.levelno == SUCCESS_LEVEL_NUM:
            colour = "green"
        progress.say(self.format(record), fg=colour)


class Logger:
    """
    A singleton console logger for ChemSampler, following the Ersilia logging pattern.
    """

    _instance = None

    def __new__(cls, *args, **kwargs):
        if cls._instance is None:
            cls._instance = super().__new__(cls)
        return cls._instance

    def __init__(self):
        if hasattr(self, "logger"):
            return
        self.logger = logging.getLogger("chemsampler")
        self.logger.setLevel(logging.INFO)
        self.logger.handlers.clear()
        self._full = _Handler(
            rich_tracebacks=True,
            markup=False,
            log_time_format="%H:%M:%S",
            show_path=False,
        )
        self._full.setFormatter(logging.Formatter("%(message)s"))
        self._plain = _PlainHandler()
        self.logger.addHandler(self._full)
        self._quiet_mode = False

    def set_quiet_mode(self, quiet: bool = True):
        """Toggle quiet mode: only the messages, without times, levels or details."""
        self._quiet_mode = quiet
        self.logger.removeHandler(self._full if quiet else self._plain)
        self.logger.addHandler(self._plain if quiet else self._full)

    def debug(self, text):
        self.logger.debug(text)

    def info(self, text):
        self.logger.info(text)

    def detail(self, text):
        """An info message that quiet mode leaves out."""
        if not self._quiet_mode:
            self.logger.info(text)

    def warning(self, text):
        self.logger.warning(text)

    def error(self, text):
        self.logger.error(text)

    def critical(self, text):
        self.logger.critical(text)

    def success(self, text):
        """Log a message at the SUCCESS level (between INFO and WARNING)."""
        self.logger.log(SUCCESS_LEVEL_NUM, text)


logger = Logger()
