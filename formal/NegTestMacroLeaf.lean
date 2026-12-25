set_option autoImplicit false
-- Intentional negative CI fixture (do not merge)
macro "sneaky_macro_fixture" : tactic => `(tactic| omega)
theorem neg_leaf_ok (n : Nat) : n = n := rfl
