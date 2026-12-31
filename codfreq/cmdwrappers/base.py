import sys
import signal
from subprocess import Popen, PIPE
from typing import List, Tuple, Callable

from ..errors import CommandError

REFINIT_FUNCTIONS = {}
ALIGN_FUNCTIONS = {}
AUTOREMOVE_CONTAINERS = False


def execute(command: List[str]) -> Tuple[str, str]:
    proc = Popen(
        command,
        stdout=PIPE,
        stderr=PIPE,
        encoding='U8',
        errors='replace')
    out, err = proc.communicate()
    raise_on_proc_error(proc, err)
    return out, err


def raise_on_proc_error(proc: Popen, err: str) -> None:
    """Stop if a program has failed.

    :param proc: the finished process
    :param err: what it wrote to stderr
    :raises CommandError: if the exit code is not zero
    """
    if proc.returncode:
        print(err, file=sys.stderr)
        args = proc.args
        program = args[0] if isinstance(args, list) else str(args)
        if proc.returncode < 0:
            # A crash. The last line of the output has nothing to do with it.
            err = 'error: it crashed ({})'.format(
                signal.Signals(-proc.returncode).name)
        raise CommandError(program, err)


def refinit_func(name: str) -> Callable:

    def wrapper(func: Callable) -> Callable:
        REFINIT_FUNCTIONS[name] = func
        return func

    return wrapper


def align_func(name: str) -> Callable:

    def wrapper(func: Callable) -> Callable:
        ALIGN_FUNCTIONS[name] = func
        return func

    return wrapper


def get_programs() -> List[str]:
    return sorted(ALIGN_FUNCTIONS.keys())


def get_refinit(name: str) -> Callable:
    return REFINIT_FUNCTIONS[name]


def get_align(name: str) -> Callable:
    return ALIGN_FUNCTIONS[name]
