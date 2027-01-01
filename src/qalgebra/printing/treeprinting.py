"""Tree printer for expressions.

This is mainly for interactive use.
"""

from ._render_head_repr import render_head_repr

__all__ = []
__private__ = ['tree', 'print_tree']


def _shorten_render(renderer, max_len):
    """Return a modified `renderer` that abbreviates long representations.

    The modified renderer returns the representation of an expression, or
    `'...'` if that representation is longer than `max_len`.
    """

    def short_renderer(expr):
        res = renderer(expr)
        if len(res) > max_len:
            return '...'
        else:
            return res

    return short_renderer


def _shorten_render_unicode():
    from qalgebra.printing import unicode as unicode_printer

    return _shorten_render(unicode_printer, 15)


def _shorten_render_ascii():
    from qalgebra.printing import ascii as ascii_printer

    return _shorten_render(ascii_printer, 15)


def print_tree(
    expr,
    attr='operands',
    padding='',
    exclude_type=None,
    depth=None,
    unicode=True,
    srepr_leaves=False,
    _last=False,
    _root=True,
    _level=0,
    _print=True,
):
    """Print a tree representation of the structure of `expr`.

    Arguments:

    - `expr`: {class}`.Expression` to render
    - `attr`: The name of the attribute from which to get the children of
      `expr`
    - `padding`: Whitespace by which the entire tree is indented
    - `exclude_type`: Type (or tuple of types) that should never be expanded
      recursively
    - `depth`: Maximum depth (`int`) of the tree to be printed, or None for no
      limit
    - `unicode`: If True, use unicode line-drawing symbols for the tree, and
      print expressions in a unicode representation. If False, use an ASCII
      approximation.
    - `srepr_leaves`: Whether or not to render leaves with {func}`.srepr`,
      instead of {func}`.ascii` or {func}`.unicode`

    To obtain the result as a string, instead of printing it, use
    {func}`.tree`.
    """
    from qalgebra.printing import srepr

    lines = []
    if unicode:
        draw = {'leaf': '└─ ', 'branch': '├─ ', 'line': '│'}
        sub_render = _shorten_render_unicode()
    else:
        draw = {'leaf': '+- ', 'branch': '+- ', 'line': '|'}
        sub_render = _shorten_render_ascii()
    to_str = lambda expr: render_head_repr(
        expr, sub_render=sub_render, key_sub_render=sub_render
    )
    if _root:
        lines.append(". " + to_str(expr))
    else:
        if _last:
            lines.append(padding[:-1] + draw['leaf'] + to_str(expr))
        else:
            lines.append(padding[:-1] + draw['branch'] + to_str(expr))
    padding = padding + '  '
    try:
        children = getattr(expr, attr)
    except AttributeError:
        children = []
    if exclude_type is not None:
        if isinstance(expr, exclude_type):
            children = []
    if depth is not None:
        if depth <= _level:
            children = []
    for count, child in enumerate(children):
        if hasattr(child, attr):
            if count == len(children) - 1:
                lines += print_tree(
                    child,
                    attr,
                    padding + ' ',
                    exclude_type=exclude_type,
                    depth=depth,
                    unicode=unicode,
                    srepr_leaves=srepr_leaves,
                    _last=True,
                    _root=False,
                    _level=_level + 1,
                )
            else:
                lines += print_tree(
                    child,
                    attr,
                    padding + draw['line'],
                    exclude_type=exclude_type,
                    depth=depth,
                    unicode=unicode,
                    srepr_leaves=srepr_leaves,
                    _last=False,
                    _root=False,
                    _level=_level + 1,
                )
        else:
            if count == len(children) - 1:
                if srepr_leaves:
                    lines.append(padding + draw['leaf'] + srepr(child))
                else:
                    lines.append(padding + draw['leaf'] + to_str(child))
            else:
                if srepr_leaves:
                    lines.append(padding + draw['branch'] + srepr(child))
                else:
                    lines.append(padding + draw['branch'] + to_str(child))
    if _root:
        if _print:
            print("\n".join(lines))
        else:
            return lines
    else:
        return lines


def tree(expr, **kwargs):
    """Return the output of {func}`.print_tree` as a multiline string.

    The output uses line drawings to visualize the hierarchy of expressions
    (similar to the `tree` Unix command line program for showing directory
    trees). All keyword arguments are passed to {func}`.print_tree`.

    Calling {func}`.srepr` with `indented=True` produces a similar tree-like
    rendering of the given expression that can be re-evaluated to the original
    expression.
    """
    return "\n".join(print_tree(expr, _print=False, **kwargs))
