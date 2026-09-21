# ModCell-HPC3 Documentation Index

**Last Updated:** September 21, 2026  
**Scope:** `main` branch — `modcell3` only (no UCB / `modcell3dev`)

---

## Quick start


| Goal                       | Document                                               |
| -------------------------- | ------------------------------------------------------ |
| Build, CLI, examples, math | [USER_GUIDE.md](USER_GUIDE.md)                         |
| Architecture / source map  | [CODEBASE_DOCUMENTATION.md](CODEBASE_DOCUMENTATION.md) |
| LP solver backends         | `[../SOLVER_USAGE.md](../SOLVER_USAGE.md)`             |
| Repo overview              | `[../README.md](../README.md)`                         |


---

## Files in this directory


| File                                                   | Contents                                            |
| ------------------------------------------------------ | --------------------------------------------------- |
| [USER_GUIDE.md](USER_GUIDE.md)                         | Compilation, usage, examples, formulations          |
| [CODEBASE_DOCUMENTATION.md](CODEBASE_DOCUMENTATION.md) | Architecture, data structures, algorithms, file map |
| [DOCUMENTATION_INDEX.md](DOCUMENTATION_INDEX.md)       | This page                                           |


---

## Topic index


| Topic                       | Location                           |
| --------------------------- | ---------------------------------- |
| Build / Makefile            | USER_GUIDE §1                      |
| CLI flags / modes           | USER_GUIDE §2                      |
| Examples                    | USER_GUIDE §3                      |
| wGCP / sGCP / alpha penalty | USER_GUIDE §4                      |
| Minimizers                  | USER_GUIDE §4.3–4.4; CODEBASE §4.3 |
| NSGA-II / MPI migration     | CODEBASE §4.2                      |
| LP solvers                  | SOLVER_USAGE.md; CODEBASE §5       |


---

## Contributing

- User-facing changes → `USER_GUIDE.md`
- Implementation detail → `CODEBASE_DOCUMENTATION.md`
- Solvers → `SOLVER_USAGE.md`
- Overview → `README.md`
- Keep this index in sync

