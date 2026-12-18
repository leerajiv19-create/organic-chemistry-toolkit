"""Keep dashboard figures independent of the notebook's pyplot backend."""

from contextlib import contextmanager
from contextvars import ContextVar
from io import BytesIO

from IPython.display import Image, display
from matplotlib.figure import Figure


_inline = ContextVar("dashboard_plots", default=False)


@contextmanager
def _inline_plots():
    token = _inline.set(True)
    try:
        yield
    finally:
        _inline.reset(token)


def _subplots(rows=1, cols=1, **kwargs):
    if _inline.get():
        # No pyplot manager: even an interactive backend cannot open a window.
        fig = Figure(**kwargs)
        return fig, fig.subplots(rows, cols)
    from matplotlib import pyplot
    return pyplot.subplots(rows, cols, **kwargs)


def _show(fig):
    if _inline.get():
        png = BytesIO()
        fig.savefig(png, format="png", bbox_inches="tight")
        display(Image(data=png.getvalue(), format="png"))
    else:
        from matplotlib import pyplot
        pyplot.show()
