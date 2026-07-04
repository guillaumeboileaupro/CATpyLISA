import logging
import os 
from datetime import datetime

class EmojiFormatter(logging.Formatter):
    def __init__(self, fmt=None, datefmt=None, style='%'):
        super().__init__(fmt=fmt, datefmt=datefmt, style=style)
 	
    def format(self, record):
        original = super().format(record)
        if record.levelno == logging.INFO:
            return "ℹ️ INFO    | " + original
        elif record.levelno == logging.WARNING:
            return "⚠️ WARNING | " + original
        elif record.levelno == logging.ERROR:
            return "❌ ERROR   | " + original
        return original
    

class LoggerFormatter:
    def __init__(self):
        self.logger = logging.getLogger("LisaLogger")
        self.logger.setLevel(logging.INFO)
        self.logger.handlers.clear()
        self.logger.propagate = False
        
    def setup_logging(self):
        base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
        log_dir = os.path.join(base_dir, "log")
        os.makedirs(log_dir, exist_ok=True)

        log_file = os.path.join(log_dir, f"run_lisa_{datetime.now():%Y-%m-%d}.log")
    
        fmt = "%(asctime)s | %(message)s"
        datefmt = "%Y-%m-%d %H:%M:%S"

        formatter = EmojiFormatter(fmt, datefmt=datefmt)

        console_handler = logging.StreamHandler()
        console_handler.setLevel(logging.INFO)
        console_handler.setFormatter(formatter)
        self.logger.addHandler(console_handler)

        file_handler = logging.FileHandler(log_file, mode='w')
        file_handler.setLevel(logging.INFO)
        file_handler.setFormatter(formatter)
        self.logger.addHandler(file_handler)
     
        self.logger.info("✅ Logging started")

        return log_file
