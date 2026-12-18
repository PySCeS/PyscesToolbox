"""
Interactive force-directed graph widget used by ModelGraph.

Replaces the classic-notebook extension ``d3networkx_psctb`` (a fork of Jonathan
Frederic's ipython-d3networkx). The view is an anywidget ES module (``js/widget.js``)
drawing with a vendored copy of d3 (``js/d3.bundle.js``, built by ``js/`` in the
repository), so it runs in JupyterLab, Notebook 7, VS Code and other front ends that
support ipywidgets 8, without internet access.

The graph is plain synced state: ``nodes`` and ``links`` are lists of dicts. Assign a new
list to update the view (changing a list in place is not sent to the browser).
"""

from pathlib import Path

import anywidget
import traitlets

__all__ = ['ForceDirectedGraph']

_JS = Path(__file__).with_name('js')


def _load_esm():
    """d3 (a module-scoped ``var d3``) followed by the widget module."""
    return (_JS / 'd3.bundle.js').read_text() + '\n' + (_JS / 'widget.js').read_text()


class ForceDirectedGraph(anywidget.AnyWidget):
    """
    Force-directed graph of nodes and links, drawn with d3.

    Node dicts: ``id`` (required), ``label``, ``shape`` ('circle' or 'rect'), ``r``,
    ``fill``, ``stroke``, ``strokewidth``, ``color`` (label colour), ``font_size``,
    ``dx``/``dy`` (label offset), ``x``/``y`` (initial position; random if missing) and
    ``fixed`` (not moved by the layout forces, but can be dragged).

    Link dicts: ``source`` and ``target`` (node ids, required), ``name``, ``stroke``,
    ``strokewidth``, ``marker_end``/``marker_mid`` ('arrowhead', 'arrowheadlarge' or
    'dagger'), ``distance`` and ``strength``. Links to missing nodes are not drawn.

    The view's "Save Layout" and "Save Image" buttons call the callbacks registered with
    `on_save_layout` (with ``{node_id: (x, y)}``) and `on_save_image` (with the SVG
    source); the last values received are kept in `positions` and `svg_image`.
    """

    _esm = _load_esm()

    width = traitlets.Int(500).tag(sync=True)
    height = traitlets.Int(500).tag(sync=True)
    straight_links = traitlets.Bool(False).tag(sync=True)
    show_color_legend = traitlets.Bool(False).tag(sync=True)
    nodes = traitlets.List(traitlets.Dict()).tag(sync=True)
    links = traitlets.List(traitlets.Dict()).tag(sync=True)

    def __init__(self, **kwargs):
        super().__init__(**kwargs)
        self.positions = {}
        self.svg_image = ''
        self._layout_callbacks = []
        self._image_callbacks = []
        # Not named _handle_msg: that is ipywidgets' own entry point for all messages.
        self.on_msg(self._on_custom_msg)

    def on_save_layout(self, callback):
        """Call ``callback(positions)`` when the "Save Layout" button is clicked."""
        self._layout_callbacks.append(callback)

    def on_save_image(self, callback):
        """Call ``callback(svg_source)`` when the "Save Image" button is clicked."""
        self._image_callbacks.append(callback)

    def _on_custom_msg(self, _widget, content, _buffers):
        event = content.get('event')
        if event == 'layout':
            self.positions = {k: tuple(v) for k, v in content['positions'].items()}
            for callback in self._layout_callbacks:
                callback(self.positions)
        elif event == 'svg':
            self.svg_image = content['svg']
            for callback in self._image_callbacks:
                callback(self.svg_image)
