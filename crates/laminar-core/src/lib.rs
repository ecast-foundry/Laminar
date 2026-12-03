//! Laminar's core: columnar `G`-sets, built on Strata.
//!
//! A layered material is a chain of rows over an alphabet of tokens; one
//! finite group `G` acts on it through three actions: on the sites, on the
//! tokens and on the layers. Every definition here has its counterpart in
//! Strata (Lean 4), the certified reference; every number is tested against
//! Strata's values (`tests/strata.rs`). Vocabulary: Strata's
//! `docs/NOTATION.md`.
//!
//! | module | what | Strata |
//! |---|---|---|
//! | [`group`], [`subgroups`] | finite groups, classes, table of marks | `Framework/SubgroupLattice.lean` |
//! | [`token`] | the alphabet | `Instances/JAM/Tokens.lean` |
//! | [`spec`] | `Spec`, `ColumnarSpec`, flip specs | `Framework/Spec.lean`, `ProductSpec.lean`, `Flip.lean` |
//! | [`chain`] | chains, rows and columns, syntaxes | `S.Chain n`, `Chain.column` |
//! | [`row_system`] | `RowSystem::generated`, kinds | `RowSystem.generated` |
//! | [`canonical`] | κ, orbit, stabilizer | `Framework/Canonical.lean`, `Product.lean`, `Columns.lean` |
//! | [`augment`] | enumeration by canonical augmentation | *Growing as Pruning* |
//! | [`counting`] | profiles, Burnside, marks, orbit types, chirality | `Framework/Flip.lean`, `Alphabets/Chirality.lean`, `OrbitTypes.lean` |
//! | [`adjacency`] | constraints between adjacent layers | `Framework/Adjacency.lean`, `Walks.lean` |
//! | [`periodic`] | periodic chains, polytypes | `Framework/AdjacencyPeriodic.lean`, `PeriodicWalks.lean` |
//! | [`kinds`], [`poly`] | heterostacks by composition | `Framework/Kinds.lean`, `AdjacencyKinds.lean` |
//! | [`instances`] | JAM, square, rectangle, PbO, close packing | `Instances/` |
//! | [`words`] | words of JAM chains and their classes | *Stacking as Words* |

pub mod adjacency;
pub mod augment;
pub mod canonical;
pub mod chain;
pub mod counting;
pub mod group;
pub mod instances;
pub mod kinds;
pub mod periodic;
pub mod poly;
pub mod row_system;
pub mod spec;
pub mod subgroups;
pub mod token;
pub mod words;

pub use chain::{Chain, ChainError, Syntax};
pub use group::{Elt, FiniteGroup};
pub use instances::{Instance, InstanceId};
pub use row_system::{RowChain, RowError, RowSystem};
pub use spec::{ColumnarSpec, Spec, TokenMap};
pub use subgroups::{Subgroup, SubgroupClass};
pub use token::{Dir, Token};

pub use num_bigint::BigUint;
