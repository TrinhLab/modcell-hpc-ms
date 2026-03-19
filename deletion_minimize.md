Deletion minimizer is like module minimizer.

We need the code to minimize the the number of deletion from each deletion set without hurting performance (wgcp/sgcp) in any of the production network. It will be better to have an option prioritize a particular production network if that's doable. Like module_minimizer, it will take in pop file and work on that, return a pop file. it should have a --deletion_minimizer handle, which will just perform that task. There can be a handle for a list of products_priority i do not know how that would work.
