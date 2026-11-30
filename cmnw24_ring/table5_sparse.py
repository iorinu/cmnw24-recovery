"""Table5-inspired 専用の厳密 ternary sparse challenge helpers (stdlib only)."""
from __future__ import annotations


def sample_sparse_challenge(profile, rng):
    profile.validate()
    if not hasattr(rng, "sample") or not hasattr(rng, "choice"):
        raise TypeError("rng must provide sample and choice")
    positions = rng.sample(range(profile.d), profile.challenge_weight)
    out = [0] * profile.d
    for i in positions:
        out[i] = 1 if rng.choice((False, True)) else profile.q - 1
    return out


def validate_sparse_challenge(profile, challenge):
    try:
        profile.validate()
    except (AttributeError, TypeError, ValueError):
        return False
    return (isinstance(challenge, (list, tuple)) and len(challenge) == profile.d
            and all(type(x) is int and x in (0, 1, profile.q - 1) for x in challenge)
            and sum(x != 0 for x in challenge) == profile.challenge_weight)
