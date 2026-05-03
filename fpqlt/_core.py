'''Private ctypes wrapper around a compose-physics-emitted shared library.

The :class:`_Physics_Core` knows nothing physics-aware. It locates a
registry directory, parses ``manifest.sexp`` for the slot-name vector,
allocates the flat double-precision state buffer, binds the two C entry
points exposed by the standard compose-physics emission
(``compute_residual``, ``compute_update``), and serialises every
mutator call behind a :class:`threading.Lock` so the controller is safe
under :class:`concurrent.futures.ThreadPoolExecutor` parallelism.

In a future codegen revision the manifest will record additional named
operators (``compute_create_at_<i>``, ``compute_quench_<param>``, ...)
and this module's :py:meth:`Dispatch` is the entry point that will fan
calls out to them by name. For the v1 build only the two canonical
entry points are loaded; the dispatch surface is in place so the
controller can be extended without further core surgery.
'''

from __future__ import annotations

import ctypes
import threading
from pathlib import Path

import numpy as np


type _SexpValue = str | list[_SexpValue]

_DOUBLE_POINTER: type[ctypes._Pointer[ctypes.c_double]] = ctypes.POINTER(ctypes.c_double)  # pyright: ignore[reportPrivateUsage]


def _Tokenize_Sexp(sexp_text: str) -> list[str]:
    '''Tokenise a manifest.sexp source string into a flat list of tokens.

    The compose-physics canonical writer emits parenthesised forms with
    keyword markers (``:foo``), dotted pairs (``... . ...``), double-quoted
    string literals, integers, floats, and bare symbols. The lexer here
    is precise enough for those — it does not implement read-macros,
    backslash escapes inside strings, or numeric tower coercions.
    '''
    tokens: list[str] = []
    text_index: int = 0
    text_length: int = len(sexp_text)
    while text_index < text_length:
        current_character: str = sexp_text[text_index]
        if current_character.isspace():
            text_index += 1
            continue
        if current_character in '()':
            tokens.append(current_character)
            text_index += 1
            continue
        if current_character == '"':
            string_start: int = text_index + 1
            text_index = string_start
            while text_index < text_length and sexp_text[text_index] != '"':
                text_index += 1
            tokens.append(sexp_text[string_start:text_index])
            text_index += 1
            continue
        token_start: int = text_index
        while (text_index < text_length
               and not sexp_text[text_index].isspace()
               and sexp_text[text_index] not in '()"'):
            text_index += 1
        tokens.append(sexp_text[token_start:text_index])
    return tokens


def _Parse_Sexp(token_stream: list[str], cursor: list[int]) -> _SexpValue:
    '''Recursive-descent parser over a tokenised manifest s-expression.

    Returns Python objects: lists for sublists, the literal string from
    the lexer for atoms (callers downstream interpret the atom's textual
    shape — keyword, integer, dotted-pair marker, or quoted string).
    Quoted strings are represented as :class:`str` instances and other
    atoms are passed through unchanged so the caller can differentiate
    on prefix.
    '''
    if cursor[0] >= len(token_stream):
        raise ValueError('manifest s-expression ended unexpectedly')
    head: str = token_stream[cursor[0]]
    cursor[0] += 1
    if head == '(':
        children: list[_SexpValue] = []
        while token_stream[cursor[0]] != ')':
            children.append(_Parse_Sexp(token_stream, cursor))
        cursor[0] += 1
        return children
    if head == ')':
        raise ValueError('unbalanced close-paren in manifest s-expression')
    return head


def _Locate_Subform(parsed_manifest: list[_SexpValue], head_keyword: str) -> list[_SexpValue]:
    '''Locate a sublist whose first element is HEAD-KEYWORD and return its tail.

    ``manifest.sexp`` writes every keyword field as a parenthesised
    sublist: scalar fields use the dotted-pair shape ``(:keyword . value)``,
    list-valued fields use ``(:keyword v_0 v_1 ...)``. This helper
    returns the elements following the head keyword (so a dotted-pair
    field returns ``['.', value]`` and a list field returns the values).
    '''
    for child in parsed_manifest:
        if isinstance(child, list) and child and child[0] == head_keyword:
            return child[1:]
    raise KeyError(f'manifest sublist {head_keyword!r} not found')


def _Find_Manifest_Field(parsed_manifest: list[_SexpValue], field_keyword: str) -> _SexpValue:
    '''Locate a scalar ``(:keyword . value)`` field and return the value.'''
    tail: list[_SexpValue] = _Locate_Subform(parsed_manifest, field_keyword)
    if len(tail) == 2 and tail[0] == '.':
        return tail[1]
    if len(tail) == 1:
        return tail[0]
    raise ValueError(
        f'manifest field {field_keyword!r} has unexpected shape {tail!r}'
    )


class _Physics_Core:  # pyright: ignore[reportUnusedClass]
    '''Thin ctypes wrapper around a compose-physics-emitted shared library.

    The core owns a single mutable state buffer and a single scratch
    buffer. Every C call writes its output into the scratch buffer and
    swaps after returning, so callers always observe a consistent
    state. The :py:attr:`_lock` guards the buffer-swap critical section
    against concurrent dispatch.
    '''

    __slots__ = (
        'registry_directory',
        'problem_name',
        'slot_count',
        'residual_count',
        'slot_names',
        '_slot_index',
        '_state',
        '_scratch',
        '_library',
        '_compute_residual',
        '_compute_update',
        '_lock',
    )

    registry_directory: Path
    problem_name: str
    slot_count: int
    residual_count: int
    slot_names: tuple[str, ...]


    def __init__(self, registry_directory: Path) -> None:
        self.registry_directory = registry_directory.resolve()
        manifest_path: Path = self.registry_directory / 'manifest.sexp'
        if not manifest_path.is_file():
            raise FileNotFoundError(
                f'manifest.sexp missing under registry directory {self.registry_directory}'
            )
        manifest_text: str = manifest_path.read_text()
        parsed_root: _SexpValue = _Parse_Sexp(_Tokenize_Sexp(manifest_text), [0])
        if not isinstance(parsed_root, list) or not parsed_root or parsed_root[0] != ':manifest':
            raise ValueError(
                f'manifest.sexp at {manifest_path} does not begin with (:manifest ...)'
            )
        manifest_body: list[_SexpValue] = parsed_root[1:]

        problem_name_value: _SexpValue = _Find_Manifest_Field(manifest_body, ':problem-name')
        slot_count_value:   _SexpValue = _Find_Manifest_Field(manifest_body, ':slot-count')
        residual_count_value: _SexpValue = _Find_Manifest_Field(manifest_body, ':residual-count')

        if not isinstance(problem_name_value, str):
            raise ValueError(f'manifest :problem-name has unexpected shape {problem_name_value!r}')
        self.problem_name = problem_name_value
        self.slot_count   = int(str(slot_count_value))
        self.residual_count = int(str(residual_count_value))

        slot_names_tail: list[_SexpValue] = _Locate_Subform(manifest_body, ':slot-names')
        if not all(isinstance(token, str) for token in slot_names_tail):
            raise ValueError('manifest :slot-names contains non-string entries')
        self.slot_names = tuple(token for token in slot_names_tail if isinstance(token, str))
        if len(self.slot_names) != self.slot_count:
            raise ValueError(
                f'manifest claims {self.slot_count} slots but lists {len(self.slot_names)} slot names'
            )

        files_tail: list[_SexpValue] = _Locate_Subform(manifest_body, ':files')
        library_filename: str = ''
        for file_entry in files_tail:
            if isinstance(file_entry, list) and file_entry and file_entry[0] == ':library':
                if len(file_entry) >= 3 and file_entry[1] == '.':
                    library_filename = str(file_entry[2])
                elif len(file_entry) >= 2:
                    library_filename = str(file_entry[1])
                break
        if not library_filename:
            raise KeyError('manifest :files entry has no :library filename')

        self._slot_index: dict[str, int] = {
            slot_name: slot_index
            for slot_index, slot_name in enumerate(self.slot_names)
        }
        self._state:   np.ndarray = np.zeros(self.slot_count, dtype=np.float64)
        self._scratch: np.ndarray = np.zeros(self.slot_count, dtype=np.float64)

        library_path: Path = self.registry_directory / library_filename
        self._library: ctypes.CDLL = ctypes.CDLL(str(library_path))
        self._compute_residual: ctypes._FuncPointer = self._library.compute_residual  # pyright: ignore[reportPrivateUsage]
        self._compute_update:   ctypes._FuncPointer = self._library.compute_update    # pyright: ignore[reportPrivateUsage]
        self._compute_residual.argtypes = [_DOUBLE_POINTER, _DOUBLE_POINTER]
        self._compute_residual.restype  = None
        self._compute_update.argtypes   = [_DOUBLE_POINTER, _DOUBLE_POINTER]
        self._compute_update.restype    = None

        self._lock: threading.Lock = threading.Lock()


    def Step(self) -> None:
        '''Invoke ``compute_update``: state := next(state) under the time-evolution rule.'''
        with self._lock:
            self._compute_update(
                self._state.ctypes.data_as(_DOUBLE_POINTER),
                self._scratch.ctypes.data_as(_DOUBLE_POINTER),
            )
            self._state, self._scratch = self._scratch, self._state


    def Residual(self) -> np.ndarray:
        '''Compute the residual vector for the current state and return a fresh copy.

        The residual entry order matches the order of ``:residual-rows``
        in the canonical sexp (and therefore the order of the
        author-provided ``:residual-specs`` to ``make-quantum-problem``).
        '''
        residual_buffer: np.ndarray = np.zeros(self.residual_count, dtype=np.float64)
        with self._lock:
            self._compute_residual(
                self._state.ctypes.data_as(_DOUBLE_POINTER),
                residual_buffer.ctypes.data_as(_DOUBLE_POINTER),
            )
        return residual_buffer


    def Read_Slot(self, slot_name: str) -> float:
        '''Return the current value of the named slot as a Python float.'''
        if slot_name not in self._slot_index:
            raise KeyError(f'unknown slot {slot_name!r} in problem {self.problem_name!r}')
        with self._lock:
            return float(self._state[self._slot_index[slot_name]])


    def Slot_Index(self, slot_name: str) -> int:
        '''Return the integer slot index for the named slot.'''
        if slot_name not in self._slot_index:
            raise KeyError(f'unknown slot {slot_name!r} in problem {self.problem_name!r}')
        return self._slot_index[slot_name]


    def Fire_Channel(self, input_writes: dict[str, float]) -> None:
        '''Atomic channel-firing dispatch under the lock.

        Writes the listed channel input slots, calls compute_update,
        swaps buffers. The .lisp's auto-zero specs clear the input
        slots as part of the same Step, so a single poke is a single
        Step's contribution; subsequent Steps with no poke leave the
        wavefunction unchanged by this channel.

        INPUT_WRITES maps channel input slot names to their values for
        this firing. Every name must be a slot in the problem's slot
        list; the channel mechanism in the .lisp is responsible for
        ensuring those slots auto-zero after the contribution lands.
        '''
        with self._lock:
            for slot_name, value in input_writes.items():
                if slot_name not in self._slot_index:
                    raise KeyError(f'unknown slot {slot_name!r} in problem {self.problem_name!r}')
                self._state[self._slot_index[slot_name]] = value
            self._compute_update(
                self._state.ctypes.data_as(_DOUBLE_POINTER),
                self._scratch.ctypes.data_as(_DOUBLE_POINTER),
            )
            self._state, self._scratch = self._scratch, self._state


    def State_View(self) -> np.ndarray:
        '''Return a copy of the current state buffer for analytical reads.

        Reads are unrestricted in this design: the visualiser, the
        observable helpers, and any downstream consumer take a snapshot
        via this method without going through the operator dispatch
        layer.
        '''
        with self._lock:
            return self._state.copy()
