"""
Tests for the log module.
"""

import logging
import os
import tempfile

from buscolite.log import startLogging


def test_startlogging_stdout():
    """Test startLogging function with stdout only."""
    # Call the function
    logger = startLogging()

    # Check that the logger is configured correctly
    assert isinstance(logger, logging.Logger)
    assert logger.level == logging.DEBUG

    # Check that there is one handler (stdout)
    assert len(logger.handlers) == 1
    assert isinstance(logger.handlers[0], logging.StreamHandler)
    assert logger.handlers[0].level == logging.INFO


def test_startlogging_with_file():
    """Test startLogging function with a log file."""
    # Create a temporary file for the log
    with tempfile.NamedTemporaryFile(suffix=".log", delete=False) as temp_log:
        log_path = temp_log.name

    try:
        # Call the function with a log file
        logger = startLogging(logfile=log_path)

        # Check that the logger is configured correctly
        assert isinstance(logger, logging.Logger)
        assert logger.level == logging.DEBUG

        # Check that there is at least one file handler
        # Note: The number of handlers may vary depending on previous test runs

        # Check the file handler
        file_handler = None
        for handler in logger.handlers:
            if isinstance(handler, logging.FileHandler):
                file_handler = handler
                break

        assert file_handler is not None
        assert file_handler.level == logging.DEBUG
        assert file_handler.baseFilename == log_path

        # Write a log message
        logger.info("Test log message")

        # Check that the message was written to the file
        with open(log_path, "r") as f:
            log_content = f.read()
            assert "Test log message" in log_content

    finally:
        # Clean up the temporary file
        if os.path.exists(log_path):
            os.remove(log_path)


def test_startlogging_closes_old_handlers_and_no_propagate(tmp_path):
    """Repeated startLogging calls close prior FileHandlers and disable propagation."""
    log_path = str(tmp_path / "a.log")
    logger = startLogging(logfile=log_path)
    assert logger.propagate is False
    fh = [h for h in logger.handlers if isinstance(h, logging.FileHandler)][0]
    assert fh.stream is not None and not fh.stream.closed

    startLogging()
    assert fh.stream is None or fh.stream.closed
