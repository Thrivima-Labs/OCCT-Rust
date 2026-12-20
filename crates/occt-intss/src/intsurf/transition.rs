//! Port of IntSurf_Transition.hxx/.lxx/.cxx, IntSurf_TypeTrans.hxx and IntSurf_Situation.hxx.

use crate::{Error, Result};

/// IntSurf_TypeTrans.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TypeTrans {
    In = 0,
    Out = 1,
    Touch = 2,
    Undecided = 3,
}

/// IntSurf_Situation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Situation {
    Inside = 0,
    Outside = 1,
    Unknown = 2,
}

/// IntSurf_Transition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Transition {
    pub tangent: bool,
    pub typetra: TypeTrans,
    pub situat: Situation,
    pub oppos: bool,
}

impl Default for Transition {
    fn default() -> Self {
        Transition { tangent: false, typetra: TypeTrans::Undecided, situat: Situation::Unknown, oppos: false }
    }
}

impl Transition {
    /// IntSurf_Transition(Tangent, Type)
    pub fn new_type(tangent: bool, typ: TypeTrans) -> Transition {
        Transition { tangent, typetra: typ, situat: Situation::Unknown, oppos: false }
    }
    /// IntSurf_Transition(Tangent, Situ, Oppos)
    pub fn new_touch(tangent: bool, situ: Situation, oppos: bool) -> Transition {
        Transition { tangent, typetra: TypeTrans::Touch, situat: situ, oppos }
    }
    /// SetValue(Tangent, Type)
    pub fn set_value_type(&mut self, tangent: bool, typ: TypeTrans) {
        self.tangent = tangent;
        self.typetra = typ;
    }
    /// SetValue(Tangent, Situ, Oppos)
    pub fn set_value_touch(&mut self, tangent: bool, situ: Situation, oppos: bool) {
        self.tangent = tangent;
        self.typetra = TypeTrans::Touch;
        self.situat = situ;
        self.oppos = oppos;
    }
    /// SetValue(): undecided.
    pub fn set_undecided(&mut self) {
        self.typetra = TypeTrans::Undecided;
    }
    pub fn transition_type(&self) -> TypeTrans {
        self.typetra
    }
    /// IsTangent: DomainError when undecided (an inline check, kept in release OCCT).
    pub fn is_tangent(&self) -> Result<bool> {
        if self.typetra == TypeTrans::Undecided {
            return Err(Error::Domain("IntSurf_Transition::IsTangent"));
        }
        Ok(self.tangent)
    }
    pub fn situation(&self) -> Result<Situation> {
        if self.typetra != TypeTrans::Touch {
            return Err(Error::Domain("IntSurf_Transition::Situation"));
        }
        Ok(self.situat)
    }
    pub fn is_opposite(&self) -> Result<bool> {
        if self.typetra != TypeTrans::Touch {
            return Err(Error::Domain("IntSurf_Transition::IsOpposite"));
        }
        Ok(self.oppos)
    }
}
