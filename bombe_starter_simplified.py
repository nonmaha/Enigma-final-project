"""Phase 2 STUDENT STARTER: simplified, Bombe-inspired Enigma cryptanalysis.

Uses the historical Enigma I rotor wirings and Phase 1's *simplified* model:
all rings fixed at A, three rotors I/II/III, Reflector B, correct double-stepping.

Important historical distinction: this is a SOFTWARE TEACHING MODEL, not an
accurate electrical/emulation model of a Turing-Welchman Bombe. In particular
its full-stepping rotor core and partial plugboard propagation are pedagogical
choices. A returned stop is a HYPOTHESIS, not a proven complete Enigma key.

Complete TODOs 1-7. This depends on your COMPLETED Phase 1 starter module.

Run public tests:
    python -m unittest -v test_bombe_public_simplified.py

Examples in docstrings describe expected results and may fail until TODOs
have been completed. Python 3.10+; standard library only.
"""
from __future__ import annotations

from collections import Counter
from itertools import permutations, product

from enigma_starter_simplified import (
    ALPHABET, ROTOR_SPECS, REFLECTOR_B,
    Rotor, Reflector, make_machine,
)


def normalize(text: str) -> str:
    """Uppercase and keep ASCII A-Z only.

    >>> normalize('Weather report: 06:30!')
    'WEATHERREPORT'
    """
    if not isinstance(text, str):
        raise ValueError('Expected text')
    return ''.join(c for c in text.upper() if c in ALPHABET)


def crib_alignments(ciphertext: str, crib: str) -> list[int]:
    """Return zero-based crib offsets without a same-letter collision.

    >>> crib_alignments('QAXD', 'AB')
    [0, 2]
    >>> crib_alignments('AXYZ', 'A')
    [1, 2, 3]
    """
    # TODO 1: Slide the crib over the ciphertext. Discard every offset
    # with any plaintext/ciphertext letter collision (Enigma never
    # enciphers a letter to itself). Return sorted zero-based offsets.
    c_norm = normalize(ciphertext)
    p_norm = normalize(crib)
    if not p_norm or len(p_norm) > len(c_norm):
        return []
    offsets: list[int] = []
    for offset in range(len(c_norm) - len(p_norm) + 1):
        if all(p_norm[j] != c_norm[offset + j] for j in range(len(p_norm))):
            offsets.append(offset)
    return offsets


class CribMenu:
    """A crib aligned against intercepted ciphertext, stored as letter edges.

    Each edge is (absolute_message_index, plaintext_letter, ciphertext_letter).
    The graph links plaintext and ciphertext letters, but edge labels preserve
    message position because each position has a DIFFERENT rotor permutation.

    >>> m = CribMenu('QAZB', 'HI', 1)
    >>> m.edges
    ((1, 'H', 'A'), (2, 'I', 'Z'))
    """
    def __init__(self, ciphertext: str, crib: str, offset: int):
        self._ciphertext = normalize(ciphertext)
        self._crib = normalize(crib)
        if not self._crib:
            raise ValueError('Crib must contain letters')
        if not isinstance(offset, int) or offset not in crib_alignments(self._ciphertext, self._crib):
            raise ValueError('Offset out of bounds or self-encryption collision')
        self._offset = offset
        self._edges = tuple((offset+j, p, c)
                            for j, (p, c) in enumerate(zip(self._crib, self._ciphertext[offset:offset+len(self._crib)])))

    @property
    def offset(self) -> int:
        return self._offset

    @property
    def edges(self) -> tuple[tuple[int, str, str], ...]:
        return self._edges

    @property
    def crib(self) -> str:
        return self._crib

    def degrees(self) -> dict[str, int]:
        """Count incident edges; a repeated letter may make a useful test letter."""
        # TODO 2: Return the incident edge count for each letter.
        counts: Counter[str] = Counter()
        for _, p, c in self._edges:
            counts[p] += 1
            if c != p:
                counts[c] += 1
        return dict(counts)

    def suggested_test_letter(self) -> str:
        """Choose a frequently occurring letter in the menu (ties alphabetical)."""
        # TODO 2: Prefer the highest-degree letter; alphabetically on ties.
        deg = self.degrees()
        if not deg:
            raise ValueError('Menu has no letters')
        return min(deg.keys(), key=lambda ch: (-deg[ch], ch))


def _core_tables(order: tuple[str, str, str], positions: str, last_index: int) -> list[tuple[int, ...]]:
    """Compute electrical core permutation for *every* absolute message index.

    No plugboard. Rotor stepping occurs once BEFORE each table is sampled.
    It reuses Phase 1's public Rotor interface, not private machine fields.
    """
    # TODO 4: Construct three Phase 1 Rotor objects and a Reflector.
    # For i in range(last_index + 1):
    #   * check notch states BEFORE movement
    #   * advance the necessary rotors
    #   * for every contact x=0..25, calculate rotor-only transformation
    #     R_i(x) using forward rotor trip, reflector, backward rotor trip
    # Return a list of length last_index+1, each a tuple of 26 indices.
    if last_index < 0:
        return []
    if len(order) != 3 or len(positions) != 3:
        raise ValueError('Expected three rotors and three window letters')

    left = Rotor(order[0], ROTOR_SPECS[order[0]][0], ROTOR_SPECS[order[0]][1], positions[0])
    middle = Rotor(order[1], ROTOR_SPECS[order[1]][0], ROTOR_SPECS[order[1]][1], positions[1])
    right = Rotor(order[2], ROTOR_SPECS[order[2]][0], ROTOR_SPECS[order[2]][1], positions[2])
    reflector = Reflector(REFLECTOR_B)

    tables: list[tuple[int, ...]] = []
    for _ in range(last_index + 1):
        # Check notches before stepping (Enigma double-stepping rule)
        middle_at_notch = middle.at_notch
        right_at_notch = right.at_notch

        right.advance()
        if right_at_notch or middle_at_notch:
            middle.advance()
        if middle_at_notch:
            left.advance()

        row = []
        for x in range(26):
            s = right.forward(x)
            s = middle.forward(s)
            s = left.forward(s)
            s = reflector.reflect(s)
            s = left.backward(s)
            s = middle.backward(s)
            s = right.backward(s)
            row.append(s)
        tables.append(tuple(row))

    return tables


def _assign(mapping: dict[str, str], a: str, b: str) -> bool:
    """Try to extend an involution with a <-> b; raise on contradiction."""
    if mapping.get(a, b) != b or mapping.get(b, a) != a:
        raise ValueError('Contradictory plugboard assignment')
    changed = (a not in mapping or b not in mapping)
    mapping[a] = b
    mapping[b] = a
    return changed


def _pair_count(mapping: dict[str, str]) -> int:
    return sum(a < b for a, b in mapping.items())


class BombeSimulator:
    """Search rotor settings and propagate crib-derived plugboard constraints.

    Core search is exhaustive only when the plugboard is disabled. The
    Bombe-inspired method tests ONE guessed plugboard partner for a letter in
    the menu and propagates deductions; it does NOT search every still-unknown
    plugboard connection. Therefore 'stops' are *partial* hypotheses.
    """
    def __init__(self, ciphertext: str, crib: str):
        self._ciphertext = normalize(ciphertext)
        self._crib = normalize(crib)
        if not self._crib:
            raise ValueError('Crib must contain at least one letter')

    @property
    def ciphertext(self) -> str:
        return self._ciphertext

    @property
    def crib(self) -> str:
        return self._crib

    def alignments(self) -> list[int]:
        return crib_alignments(self._ciphertext, self._crib)

    def menu(self, offset: int) -> CribMenu:
        return CribMenu(self._ciphertext, self._crib, offset)

    def search_no_plugboard(self, orders=None, offsets=None, positions=None) -> list[tuple[tuple[str, str, str], str, int]]:
        """Exhaustive exact search for a DISABLED plugboard.

        Returns ALL matches as (order, initial windows, crib offset), sorted
        in order of exploration. Candidates can be nonunique for short cribs.

        >>> c = make_machine(positions='ABC').process_text('HELLOWORLD')
        >>> ('I', 'II', 'III'), 'ABC', 0  # doctest: +SKIP
        """
        # TODO 3: Exhaustively try each allowed rotor order, three-letter
        # starting windows, and valid crib offset using make_machine(...).
        # Decrypt from index 0, since stepping before the crib still matters.
        # Return ALL matches as (order_tuple, windows, offset), in exploration
        # order, not just the first match.
        allowed_orders = (
            list(permutations(('I', 'II', 'III'), 3))
            if orders is None
            else [tuple(o) for o in orders]
        )
        candidate_offsets = (
            self.alignments() if offsets is None else list(offsets)
        )
        candidate_positions = (
            [''.join(p) for p in product(ALPHABET, repeat=3)]
            if positions is None
            else list(positions)
        )

        matches: list[tuple[tuple[str, str, str], str, int]] = []
        crib_len = len(self._crib)
        for order in allowed_orders:
            for pos in candidate_positions:
                for offset in candidate_offsets:
                    if offset < 0 or offset + crib_len > len(self._ciphertext):
                        continue
                    end_idx = offset + crib_len
                    decoded_prefix = make_machine(
                        positions=pos, order=order, pairs=()
                    ).process_text(self._ciphertext[:end_idx])
                    if decoded_prefix[offset:end_idx] == self._crib:
                        matches.append((order, pos, offset))
        return matches

    def propagate(self, menu: CribMenu, order: tuple[str, str, str], positions: str,
                  test_letter: str, guessed_partner: str, max_pairs: int = 10) -> dict:
        """Propagate one hypothesis S(test_letter)=guessed_partner across menu edges.

        At index i, S(C_i) = R_i(S(P_i)). A deduced S(x)=y *also* requires
        S(y)=x (reciprocal plugboard). Return partial mapping and checked-edge
        counts; raise ValueError for contradiction or too many pairs.

        An unvisited edge remains UNCHECKED; a success is a *possible* stop,
        not proof that a complete plugboard consistent with the crib exists.
        """
        # TODO 5: Build rotor-only permutation tables with _core_tables.
        # Let S be the unknown reciprocal plugboard, R_i the rotor+reflector
        # core at absolute index i: S(C_i) = R_i(S(P_i)).
        # Begin with S(test_letter)=guessed_partner and its reciprocal.
        # Propagate until nothing new is learned. Contradictions must raise
        # ValueError. Reject > max_pairs nontrivial swaps.
        # Return partial mapping, pair list, fixed letters, and counts of
        # checked / unresolved menu edges (see instructor specification).
        if test_letter not in ALPHABET or guessed_partner not in ALPHABET:
            raise ValueError('Letters must be in A-Z')
        if not menu.edges:
            raise ValueError('Menu has no edges')

        max_idx = max(idx for idx, _, _ in menu.edges)
        tables = _core_tables(order, positions, max_idx)

        mapping: dict[str, str] = {}
        _assign(mapping, test_letter, guessed_partner)
        if _pair_count(mapping) > max_pairs:
            raise ValueError('Exceeded maximum plugboard pairs')

        changed = True
        while changed:
            changed = False
            for msg_idx, p_let, c_let in menu.edges:
                r_table = tables[msg_idx]
                if p_let in mapping:
                    p_sub = ALPHABET.index(mapping[p_let])
                    target_c = ALPHABET[r_table[p_sub]]
                    if _assign(mapping, c_let, target_c):
                        changed = True
                if c_let in mapping:
                    c_sub = ALPHABET.index(mapping[c_let])
                    target_p = ALPHABET[r_table[c_sub]]
                    if _assign(mapping, p_let, target_p):
                        changed = True

                if _pair_count(mapping) > max_pairs:
                    raise ValueError('Exceeded maximum plugboard pairs')

        checked_edges = 0
        unchecked_edges = 0
        for msg_idx, p_let, c_let in menu.edges:
            r_table = tables[msg_idx]
            if p_let in mapping and c_let in mapping:
                expected_c = ALPHABET[r_table[ALPHABET.index(mapping[p_let])]]
                expected_p = ALPHABET[r_table[ALPHABET.index(mapping[c_let])]]
                if mapping[c_let] == expected_c and mapping[p_let] == expected_p:
                    checked_edges += 1
                else:
                    raise ValueError('Contradictory edge constraint')
            else:
                unchecked_edges += 1

        pairs = tuple(sorted(f'{a}{b}' for a, b in mapping.items() if a < b))
        fixed_letters = sorted(ch for ch, partner in mapping.items() if ch == partner)

        return {
            'positions': positions,
            'test_letter': test_letter,
            'guessed_partner': guessed_partner,
            'mapping': dict(sorted(mapping.items())),
            'pairs': pairs,
            'fixed_letters': fixed_letters,
            'checked_edges': checked_edges,
            'unresolved_edges': unchecked_edges,
        }

    def run_menu(self, menu: CribMenu, order: tuple[str, str, str],
                 positions_to_try, test_letter: str | None = None,
                 partners: str = ALPHABET, max_pairs: int = 10) -> list[dict]:
        """Generate partial Bombe-inspired stops for the supplied rotor candidates.

        Recommended initial exercise: supply 2-5 possible initial windows, NOT
        all 17,576. The optional partner list enables a classroom hypothesis.
        """
        # TODO 6: For each candidate starting window and each hypothesized
        # partner, call propagate(). Discard contradictions and report all
        # surviving partial hypotheses. Never claim they are complete keys.
        chosen_letter = menu.suggested_test_letter() if test_letter is None else test_letter
        stops: list[dict] = []
        for pos in positions_to_try:
            for partner in partners:
                try:
                    result = self.propagate(
                        menu=menu,
                        order=order,
                        positions=pos,
                        test_letter=chosen_letter,
                        guessed_partner=partner,
                        max_pairs=max_pairs,
                    )
                except ValueError:
                    continue
                stops.append(result)
        return stops


class CandidateChecker:
    """Verify FULL candidate configurations using the completed Phase 1 Enigma.

    A Bombe stop usually has only PARTIAL plugboard wiring; this checker
    requires a full hypothesized set of pairs before a conclusive crib test.
    """
    def __init__(self, ciphertext: str, crib: str, offset: int):
        self.menu = CribMenu(ciphertext, crib, offset)
        self._ciphertext = normalize(ciphertext)

    def check(self, order: tuple[str, str, str], positions: str, pairs=()) -> dict:
        # TODO 7: Build a fresh completed Phase 1 machine with ALL proposed
        # plugboard pairs, decrypt the ciphertext, and check its crib slice.
        # Return a dict matching the documented instructor interface.
        plaintext = make_machine(
            positions=positions,
            order=order,
            pairs=pairs,
        ).process_text(self._ciphertext)
        start = self.menu.offset
        end = start + len(self.menu.crib)
        matches_crib = (
            0 <= start and end <= len(plaintext) and plaintext[start:end] == self.menu.crib
        )
        return {
            'order': tuple(order),
            'positions': positions,
            'pairs': tuple(pairs),
            'matches_crib': matches_crib,
            'plaintext': plaintext,
        }


def main():
    """Run the classroom exercise after completing the TODO methods."""
    ciphertext = 'CLLRHUOGSYSDBJNMEBPBEVSGHYBSB'
    attack = BombeSimulator(ciphertext, 'WETTERVORHERSAGE')
    print('Phase 2 classroom intercept (synthetic data)')
    print('Ciphertext:', ciphertext)
    print('Plausible alignments:', attack.alignments())
    print('Use search_no_plugboard to recover all matching rotor positions.')


if __name__ == '__main__':
    main()
