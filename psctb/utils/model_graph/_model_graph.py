import json
from contextlib import contextmanager
from os import path
from typing import ClassVar

import ipywidgets as widgets
from IPython.display import display
from numpy import floor
from pysces import ModelMap
from sympy import Symbol

from ... import modeltools
from ..misc import split_coefficient
from ._widget import ForceDirectedGraph

__author__ = 'carl'

__all__ = ['ModelGraph']


def extract_svg_from_xml(xml_string):
    start_string = '<svg'
    end_string = '</svg>'

    start_index = xml_string.index(start_string)
    end_index = xml_string.index(end_string) + len(end_string)

    return xml_string[start_index:end_index]


class ModelGraph:
    """
    Interactive graph of a model's reaction network, mainly for showing SymCA control
    patterns (see ``CCoef.highlight_patterns``).

    Species are circles, reactions squares. Links run from a reaction to its substrates
    and (with an arrowhead) to its products, and from a modifier to the reactions it
    modifies (grey, dashed). Each link is named after its elasticity (``ecR1_S1``).
    Nodes are placed by hand: drag them, then click "Save Layout" to store the layout for
    the model, or pass a layout file as ``pos_dic``.
    """

    SPECIES_NODE: ClassVar[dict] = {
        'fill': '#FF6138',
        'stroke': '#FF6138',
        'color': 'black',
        'shape': 'circle',
        'dx': -12,
        'dy': -15,
        'font_size': 20,
        'fixed': True,
        'r': 11,
        'strokewidth': '1.5px',
    }

    REACTION_NODE: ClassVar[dict] = {
        'fill': '#00A388',
        'stroke': '#00A388',
        'color': 'black',
        'shape': 'rect',
        'dx': -12,
        'dy': -15,
        'font_size': 20,
        'fixed': True,
        'r': 8,
        'strokewidth': '1.5px',
    }

    RGB_RGB_RGB_: ClassVar[dict] = {
        0: 'rgb(94,79,162)',
        1: 'rgb(50,136,189)',
        2: 'rgb(102,194,165)',
        3: 'rgb(171,221,164)',
        4: 'rgb(230,245,152)',
        5: 'rgb(254,224,139)',
        6: 'rgb(253,174,97)',
        7: 'rgb(244,109,67)',
        8: 'rgb(213,62,79)',
        9: 'rgb(158,1,66)',
        10: 'rgb(158,1,66)',
    }

    DUMMY_SINK_NAMES: ClassVar[list] = ['dummy', 'sink']

    def __init__(self, mod, pos_dic=None, analysis_method=None, base_name=None):
        super().__init__()
        self._force_directed_graph = ForceDirectedGraph(height=500, width=900)
        self.mod = mod
        self._model_map = ModelMap(mod)
        self._nodes_fixed = True
        # Graph state: node id -> attributes, elasticity name -> link attributes. Sent to
        # the widget as lists by _push(), at the end of each public method (_batch()).
        self._nodes = {}
        self._links = {}
        self._hold = 0
        self._dirty = False
        if not analysis_method:
            analysis_method = 'modelgraph'
        self._analysis_method = analysis_method
        self._working_dir = modeltools.make_path(self.mod, self._analysis_method)

        self._default_base_name = 'model_scheme'
        self._pod_dict_dir = modeltools.make_path(self.mod, 'modelgraph')

        if not base_name:
            base_name = self._default_base_name
        self._base_name = base_name

        self._top_box = widgets.VBox()
        self._big_box = widgets.VBox()
        self._big_box.children = (
            self._top_box,
            widgets.HTML('<hr>'),
            self._force_directed_graph,
        )

        if not pos_dic:
            try:
                with open(path.join(self._pod_dict_dir, 'graph_layout.dict')) as f:
                    self._pos_dic = json.load(f)
            except (OSError, ValueError):
                self._clear_pos_dic()
        elif pos_dic == 'clear':
            self._clear_pos_dic()
        else:
            with open(pos_dic) as f:
                self._pos_dic = json.load(f)

        self._ec_dict = {}
        self._force_directed_graph.on_save_layout(self._save_layout)
        self._force_directed_graph.on_save_image(lambda svg: self.save())

    def _clear_pos_dic(self):
        self._pos_dic = {}
        for sp in self._model_map.species:
            self._pos_dic[sp.name] = ('none', 'none')
        for rx in self._model_map.reactions:
            self._pos_dic[rx.name] = ('none', 'none')

    def _save_layout(self, positions):
        """Store the positions sent by the "Save Layout" button for this model."""
        self._pos_dic = {name: list(xy) for name, xy in positions.items()}
        with open(path.join(self._pod_dict_dir, 'graph_layout.dict'), 'w') as f:
            json.dump(self._pos_dic, f)

    @contextmanager
    def _batch(self):
        """Send the graph to the widget once, after all changes in the block."""
        self._hold += 1
        try:
            yield
        finally:
            self._hold -= 1
            if not self._hold and self._dirty:
                self._dirty = False
                self._force_directed_graph.nodes = [dict(v) for v in self._nodes.values()]
                self._force_directed_graph.links = [dict(v) for v in self._links.values()]

    def _changed(self):
        self._dirty = True
        if not self._hold:
            with self._batch():
                pass

    def _add_node(self, name, style):
        node = {'id': name, 'label': name, **style}
        pos = self._pos_dic.get(name)
        if pos:
            x, y = pos
            if isinstance(x, (int, float)) and isinstance(y, (int, float)):
                node['x'], node['y'] = x, y
        self._nodes[name] = node
        self._changed()

    def _make_species_nodes(self):
        for species in self._model_map.species:
            self._add_node(species.name, ModelGraph.SPECIES_NODE)

    def _make_reaction_nodes(self):
        for reaction in self._model_map.reactions:
            self._add_node(reaction.name, ModelGraph.REACTION_NODE)

    def _add_link(self, elas, source, target, **style):
        """(Re)set the link for elasticity elas to its default style."""
        self._links[elas] = {
            'source': source,
            'target': target,
            'name': elas,
            'strokewidth': '2px',
            'distance': 200,
            **style,
        }
        self._ec_dict[elas] = (source, target)
        self._changed()

    def _make_substrate_links(self):
        for species in self._model_map.species:
            for reaction in species.isSubstrateOf():
                elas = f'ec{reaction}_{species.name}'
                self._add_link(elas, reaction, species.name, stroke='black')

    def _make_product_links(self):
        for species in self._model_map.species:
            for reaction in species.isProductOf():
                elas = f'ec{reaction}_{species.name}'
                self._add_link(
                    elas, reaction, species.name, stroke='black', marker_end='arrowhead'
                )

    def _make_modifier_links(self):
        for species in self._model_map.species:
            for reaction in species.isModifierOf():
                elas = f'ec{reaction}_{species.name}'
                self._add_link(
                    elas, species.name, reaction, stroke='gray', marker_end='dagger'
                )

    def remove_external_modifier_links(self):
        with self._batch():
            for species in self._model_map.species:
                for reaction in species.isModifierOf():
                    if species.name in self.mod.parameters:
                        self.change_link_properties(
                            f'ec{reaction}_{species.name}', {'strokewidth': '0px'}
                        )

    def remove_dummy_sinks(self):
        """Remove the nodes named in DUMMY_SINK_NAMES (their links are not drawn)."""
        with self._batch():
            for each in ModelGraph.DUMMY_SINK_NAMES:
                if self._nodes.pop(each, None) is not None:
                    self._changed()

    def change_link_properties(self, elas, prop_dic=None, only_overwrite=False):
        """
        Change the attributes of the link of elasticity elas; with only_overwrite, only
        those it already has (e.g. a highlight does not add an arrowhead to a substrate).
        """
        link = self._links.get(elas)
        if link and prop_dic:
            for k, v in prop_dic.items():
                if k in link or not only_overwrite:
                    link[k] = v
            self._changed()

    def reset_node_properties(self):
        with self._batch():
            for species in self._model_map.species:
                self.change_node_properties(species.name, ModelGraph.SPECIES_NODE)
            for reaction in self._model_map.reactions:
                self.change_node_properties(reaction.name, ModelGraph.REACTION_NODE)

    def change_node_properties(self, node_name, prop_dic=None):
        node = self._nodes.get(node_name)
        if node and prop_dic:
            node.update(prop_dic)
            self._changed()

    def draw_all_links(self):
        with self._batch():
            self._make_substrate_links()
            self._make_product_links()
            self._make_modifier_links()

    @property
    def nodes_fixed(self):
        return self._nodes_fixed

    @nodes_fixed.setter
    def nodes_fixed(self, value):
        self._nodes_fixed = value
        with self._batch():
            for node in self._model_map.reactions + self._model_map.species:
                self.change_node_properties(node.name, {'fixed': self._nodes_fixed})

    @property
    def straight_links(self):
        return self._force_directed_graph.straight_links

    @straight_links.setter
    def straight_links(self, value):
        self._force_directed_graph.straight_links = value

    @property
    def height(self):
        return self._force_directed_graph.height

    @height.setter
    def height(self, value):
        self._force_directed_graph.height = value

    @property
    def width(self):
        return self._force_directed_graph.width

    @width.setter
    def width(self, value):
        self._force_directed_graph.width = value

    def save(self, file_name=None):
        """
        Save the image of the graph as SVG.

        The image is made in the browser: click "Save Image" below the graph (which also
        calls this method). Without a file name it goes to the model's working
        directory, named after the graph (e.g. the control pattern shown).

        Parameters
        ----------
        file_name : str, Optional (default : None)
            An optional path to which the image will be saved.

        Returns
        -------
        None
        """
        svg = self._force_directed_graph.svg_image
        if not svg:
            raise RuntimeError(
                'No image yet: click "Save Image" below the graph (the image is made '
                'in the browser), or call save() after clicking it.'
            )
        svg = extract_svg_from_xml(svg)

        file_name = modeltools.get_file_path(
            working_dir=self._working_dir,
            internal_filename=self._base_name,
            fmt='svg',
            file_name=file_name,
        )

        with open(file_name, 'w') as f:
            f.write(svg)

    def show(self, no_links=False, clear_top_box=True):
        if clear_top_box:
            self._top_box.children = ()
        self._base_name = self._default_base_name
        display(self._big_box)
        with self._batch():
            self._nodes.clear()
            self._links.clear()
            self._changed()
            self._make_species_nodes()
            self._make_reaction_nodes()
            self.nodes_fixed = self._nodes_fixed
            if not no_links:
                self.draw_all_links()

    def _highlight(self, cc_name, cp, show_dummy_sinks, show_external_modifier_links):
        """Draw the links of control pattern cp of the control coefficient cc_name."""
        _, controlled, controller = split_coefficient(cc_name, self.mod)
        species_names = [species.name for species in self._model_map.species]
        colour = ModelGraph.RGB_RGB_RGB_[int(floor(cp.percentage / 10))]
        with self._batch():
            self.reset_node_properties()
            self.draw_all_links()
            self._force_directed_graph.show_color_legend = True
            if controlled in species_names:
                self.change_node_properties(
                    controlled, {'stroke': '#8B361E', 'strokewidth': '3px'}
                )
            self.change_node_properties(
                controller, {'stroke': '#006B58', 'strokewidth': '3px'}
            )
            for sym in cp.numerator.atoms(Symbol):
                self.change_link_properties(
                    str(sym),
                    {
                        'strokewidth': '20px',
                        'marker_end': 'arrowheadlarge',
                        'stroke': colour,
                    },
                    only_overwrite=True,
                )
            if not show_dummy_sinks:
                self.remove_dummy_sinks()
            if not show_external_modifier_links:
                self.remove_external_modifier_links()

    def highlight_cp(
        self, cp, show_dummy_sinks=False, show_external_modifier_links=False
    ):
        title = widgets.HTMLMath('Control Patterns for $' + cp.parent.latex_name + '$')
        cp_repr = widgets.HTMLMath(cp._repr_latex_())
        hr = widgets.HTML('<hr>')
        titles = widgets.VBox()
        titles.children = (title, hr, cp_repr, hr)
        self._top_box.children = (titles,)
        with self._batch():
            self.show(clear_top_box=False)
            self._highlight(
                cp.parent.name, cp, show_dummy_sinks, show_external_modifier_links
            )
        self._base_name = cp.parent.name + '_' + cp.name

    def highlight_cc(
        self, cc, show_dummy_sinks=False, show_external_modifier_links=False
    ):
        title = widgets.HTMLMath('Control Patterns for $' + cc.latex_name + '$')
        cp_repr = widgets.HTMLMath('$~$')

        def onclick_maker(cp):
            def click(sender):
                self._base_name = cc.name + '_' + cp.name
                self._highlight(
                    cc.name, cp, show_dummy_sinks, show_external_modifier_links
                )
                cp_repr.value = cp._repr_latex_()

            return click

        button_list = []
        for k, v in cc.control_patterns.items():
            but = widgets.Button()
            but.description = k
            but.on_click(onclick_maker(v))
            button_list.append(but)

        hr = widgets.HTML('<hr>')

        titles = widgets.VBox()
        titles.children = (title, hr, cp_repr, hr)
        buttons = widgets.HBox()
        buttons.children = tuple(button_list)
        self._top_box.children = (titles, buttons)
        with self._batch():
            self.show(clear_top_box=False)
            if not show_dummy_sinks:
                self.remove_dummy_sinks()
            if not show_external_modifier_links:
                self.remove_external_modifier_links()
