:orphan:

Custom Pathway YAML specification
========================================

Custom pathways can be loaded from YAML files with the following layout. The document requires three top-level sections: 

1. entities
    - defines the individual transcripts/proteins/metabolites/lipids that will be included in the pathway
    - equivalent identifiers can be provided for each entity as needed to support mapping -omics data
    - each entity is assigned a unique integer `entity_id` used to link them to pathway nodes
2. nodes 
    - determines the position of a node within the pathway and connects it to an annotation (by `entity_id`)
    - each node is assigned a unique integer `node_id` used to define pathway edges
3. edges
    - specifies directional relationships between pathway nodes (referenced by `node_id`)
    - the type attribute indicates the type of relationship the edge represents, and must be one of:
        - `REACTION`
        - `INHIBITION`
        - `ACTIVATION`

.. image:: /_static/custom_pathway_yaml_specification.png
   :alt: YAML specification
   :width: 600px
   :align: center

