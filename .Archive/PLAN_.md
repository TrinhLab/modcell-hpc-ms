## Flux calculation saving
For each population for all modules, optimization result is compared and pass to next geenration. We want to save the flux distribution as well for all reaction.
1. Flux need to saved for all population and all modules.
2. Flux saving need to be in a table where row index are all reactions from all production netowrk. Columns are for each production module. We will also need to save population information - which reactions are deleted in which population and generation. This can be additional information saving or incorporated into flux saving.
3. We will have the option to choose whether we want to save the flux for each generation, after specific intervals or only the final generation
4. For saving population information, we will need to save another table with population index, deletions, module specific insertions (separate column for each production module), and wgcp objective for each production module. We will have the option to save for all generation, at specific interval or only the final generation. Right now we save final generation information in pop file. We need to decide whether we keep pop format for this, or save as csv or tsv or something more efficient.
5. Data saving format: which is the most efficient, low memeory format? 
    We will have a table for each population member in each generation.
    One way can be multi-tiered file structure or tensor: reaction flux X production module X population X generation. 
    Core is important if parallel format is used. Should we have that in tensor or save separate files for each core.
6. For data saving we need to decide up to what decimal place we want to keep. For flux distribution, 1e-6 should be sufficient.
7. While saving flux distribution, we can drop the reaction rows which does not have any non-zero value across all module columns, populations, generations. (For saving memeory)

## EC model integration
We need enzyme constrained (EC) model integration into modcell-hpc. What we need:
1. production network saving for ec-models:
    + add reactions, metabolites, proteins from reaction table, metabolite table, pathway table to ec model
    + mps (preferred) or file format for each of the production network
    + calculate necessary metric such as max_prod_growth, max_prod_non_growth etc. 