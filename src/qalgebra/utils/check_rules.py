"""Utilities for algebraic rules."""

import inspect
from collections import OrderedDict

__all__ = []

__private__ = ['check_rules_dict']


def check_rules_dict(rules):
    """Verify the `rules` for the `_rules` or `_binary_rules` class attribute.

    Specifically, `rules` must be an
    {class}`~collections.OrderedDict`-compatible object (list of key-value
    tuples, {class}`dict`, {class}`~collections.OrderedDict`) that maps a rule
    name ({class}`str`) to a rule. Each rule consists of a {class}`.Pattern`
    and a replacement callable. The pattern must be set up to match a
    `ProtoExpr`. That is, the pattern should be constructed through the
    {func}`.pattern_head` routine. The names of the arguments of the
    replacement callable must be the wildcard names in the pattern.

    Returns an {class}`~collections.OrderedDict` of rules.

    Raises:

    - {exc}`TypeError`: if `rules` is not compatible with
      {class}`~collections.OrderedDict`, the keys in `rules` are not strings,
      or a rule is not a tuple that starts with a {class}`.Pattern`
    - {exc}`ValueError`: if the `head` attribute of any pattern is not
      `ProtoExpr`, if a replacement is not callable or has arguments that don't
      match the wildcard names in the pattern, or if there are duplicate keys
      in `rules`
    """
    from qalgebra.pattern_matching import Pattern, ProtoExpr

    if hasattr(rules, 'items'):
        items = rules.items()  # `rules` is already a dict / OrderedDict
    else:
        items = rules  # `rules` is a list of (key, value) tuples
    keys = set()
    for key_rule in items:
        try:
            key, rule = key_rule
        except ValueError:
            raise TypeError("rules does not contain (key, rule) tuples")
        if not isinstance(key, str):
            raise TypeError("Key '%s' is not a string" % key)
        if key in keys:
            raise ValueError("Duplicate key '%s'" % key)
        else:
            keys.add(key)
        try:
            pat, replacement = rule
        except TypeError:
            raise TypeError(
                "Rule in '%s' is not a (pattern, replacement) tuple" % key
            )
        if not isinstance(pat, Pattern):
            raise TypeError("Pattern in '%s' is not a Pattern instance" % key)
        if pat.head is not ProtoExpr:
            raise ValueError(
                "Pattern in '%s' does not match a ProtoExpr" % key
            )
        if not callable(replacement):
            raise ValueError("replacement in '%s' is not callable" % key)
        else:
            arg_names = inspect.signature(replacement).parameters.keys()
            if not arg_names == pat.wc_names:
                raise ValueError(
                    "arguments (%s) of replacement function differ from the "
                    "wildcard names (%s) in pattern"
                    % (
                        ", ".join(sorted(arg_names)),
                        ", ".join(sorted(pat.wc_names)),
                    )
                )
    return OrderedDict(rules)
