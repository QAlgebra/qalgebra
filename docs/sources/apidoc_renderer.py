"""Custom autodoc2 renderer for the API pages."""

from autodoc2.render.myst_ import MystRenderer


class Renderer(MystRenderer):
    """MyST renderer that omits the value of data and attributes.

    The values are determined by static analysis, and would show as "None" for
    anything that is not a literal.
    """

    def render_data(self, item):
        """Create the content for a data or attribute item."""
        lines = iter(super().render_data(item))
        for line in lines:
            if line == ":value: >":
                next(lines)  # the value, on a separate line
            elif not line.startswith(":value:"):
                yield line
