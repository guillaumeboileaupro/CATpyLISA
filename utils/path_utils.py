import os
import inspect

def get_main_script_path():
    """
    Returns the absolute path of the main script launched by the user.
    Works even when called from an imported module.
    """
    return os.path.abspath(inspect.stack()[-1].filename)

def get_main_script_dir():
    """
    Returns the directory containing the main script launched by the user.
    """
    return os.path.dirname(get_main_script_path())
