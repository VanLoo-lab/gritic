# Route catalogue

`gritic.route_catalogue` supplies immutable evolutionary route topologies.
GRITIC includes the module and its compressed data.
Reading the catalogue requires only standard-library modules.

The catalogue contains **2,796 routes across 31 copy-number states**.
It covers GRITIC's permitted timing states, plus the `2+0`, `2+1`, and `2+2`
WGD states used for route construction and pooled-WGD models. Topologies are
stored once with all valid WGD annotations. Lookup selects the requested
WGD status and route restriction.

See [GRITIC outputs](../docs/outputs.md#_route_tabletsv) for the route table and [Python examples](../docs/development.md) for reading a fitted sample.

## Read a route

To inspect a fitted route, take `Major_CN`, `Minor_CN`, `WGD_Status` and `Route` from the same row of the [route table](../docs/outputs.md#_route_tabletsv). Pass the status as a Python boolean. The example selects the first catalogue route for a `3+1` segment in a WGD-positive sample. Catalogue order is independent of posterior probability.

```python
from gritic.route_catalogue import get_route, get_routes

routes = get_routes(3, 1, True)
route = get_route(3, 1, True, routes[0].short_id)
for node in route.nodes:
    print(node.node_id, node.parent_id, node.allele, node.wgd, node.terminal)
```

`get_routes(major_cn, minor_cn, wgd_status, wgd_trees_status="Default")`
returns a tuple in the original GRITIC generation order. The supported modes
are `Default`, `No_WGD`, `Only_WGD`, and `Only_WGD_2+2`. The latter two require
at least one and at least two WGD nodes, respectively. As in GRITIC's reference
enumerator, restrictions apply only when `wgd_status` is true.

`get_route(major_cn, minor_cn, wgd_status, route_id)` resolves an exact full
hash or the nine-character `Route` identifier currently written by GRITIC.
Lookup validates the model state and requires a unique match. Unsupported
states, unknown modes, and unmatched identifiers raise `ValueError`. Lookup
does not generate candidates or guess an alternative identity convention.

Each frozen `CatalogueRoute` contains `route_id`, `major_cn`, `minor_cn`,
`nodes`, and `mirror_route_id`, plus its derived `short_id` property. Each
frozen `CatalogueNode` contains `node_id`, `parent_id`, `allele`, `wgd`, and
`terminal`. Node numbers and order are the reference generator's values, so
they align with saved gain timing tables and `Timing_Node_ID` arrays. Mirror
IDs preserve the ordered Major/Minor relationship of balanced states.

The catalogue contains structural information only. Posterior timings,
intervals, route probabilities, sample WGD summaries, and model/target
metadata come from each sample's output files. In particular, consumers of
pooled-WGD archives must use their fitted-model metadata when resolving a
route. Target copy numbers may differ from the fitted geometry.

## Identity and reproducibility

The data format is `gritic_route_catalogue`, stored in [`gritic/route_catalogue/data/routes.json.gz`](../gritic/route_catalogue/data/routes.json.gz).
The Major and Minor components receive directed Weisfeiler-Lehman hashes,
which are combined in allele order with MD5 and the fixed `ordered-alleles`
namespace. Consumers load these frozen identifiers directly. The catalogue
has no separate schema or identity version fields.

`gritic.route_catalogue.catalogue_metadata()` describes coverage, hash construction, and node order.
There are no alternate hash conventions or compatibility tables in the runtime.

The catalogue generator uses GRITIC's NetworkX dependency, declared in
[`pyproject.toml`](../pyproject.toml). NetworkX 3.5, 3.6, 3.6.1, and 3.7 each
reproduced the committed catalogue byte for byte. To verify the catalogue, run these commands from the GRITIC repository root with your virtual environment active.

```bash
python -m pip install -e . pytest
python tools/build_route_catalogue.py --check
python -m pytest -q tests/test_route_catalogue_data.py
```

To regenerate the data, run the generator without `--check`. It writes a
deterministic compressed JSON resource and checks
structural validity, full and shortened ID uniqueness within each state,
and reciprocal mirror mappings. Tests compare every supported state and
restriction against the reference enumerator, including node IDs, edges,
attributes, hash values, mirror IDs, and ordering. Additional tests verify
runtime isolation from inference and graph libraries.
