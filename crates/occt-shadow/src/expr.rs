//! Minimal expression & unit evaluator for GraphiCAD parameter expressions
//! (e.g., `"height"`, `"width + 20 mm"`, `"-57.5 mm"`, `"0 deg"`, `"1.5 in"`).
//!
//! SPDX-License-Identifier: LGPL-2.1-only WITH OCCT-exception-1.0

use std::collections::HashMap;

/// Evaluate a parameter expression in millimeters (for lengths) or radians (for angles).
pub fn eval_expr(input: &str, vars: &HashMap<String, f64>) -> Result<f64, String> {
    let mut parser = Parser::new(input, vars);
    let val = parser.parse_add_sub()?;
    parser.skip_ws();
    if !parser.at_end() {
        return Err(format!("unexpected trailing input in `{input}` at `{}`", &input[parser.pos..]));
    }
    if !val.is_finite() {
        return Err(format!("non-finite result evaluating `{input}`"));
    }
    Ok(val)
}

/// Evaluate a map of string variable definitions (resolving simple forward references).
pub fn resolve_variables(raw: &serde_json::Map<String, serde_json::Value>) -> HashMap<String, f64> {
    let mut out = HashMap::new();
    let mut pending: Vec<(String, String)> = raw
        .iter()
        .filter_map(|(k, v)| match v {
            serde_json::Value::String(s) => Some((k.clone(), s.clone())),
            serde_json::Value::Number(n) => n.as_f64().map(|x| {
                out.insert(k.clone(), x);
                None
            })?,
            _ => None,
        })
        .collect();

    for _ in 0..8 {
        if pending.is_empty() {
            break;
        }
        let mut next = Vec::new();
        let mut progressed = false;
        for (k, expr) in pending {
            if let Ok(v) = eval_expr(&expr, &out) {
                out.insert(k, v);
                progressed = true;
            } else {
                next.push((k, expr));
            }
        }
        pending = next;
        if !progressed {
            break;
        }
    }
    out
}

struct Parser<'a> {
    s: &'a str,
    pos: usize,
    vars: &'a HashMap<String, f64>,
}

impl<'a> Parser<'a> {
    fn new(s: &'a str, vars: &'a HashMap<String, f64>) -> Self {
        Self { s, pos: 0, vars }
    }

    fn at_end(&self) -> bool {
        self.pos >= self.s.len()
    }

    fn peek(&self) -> Option<char> {
        self.s[self.pos..].chars().next()
    }

    fn skip_ws(&mut self) {
        while let Some(c) = self.peek() {
            if c.is_whitespace() {
                self.pos += c.len_utf8();
            } else {
                break;
            }
        }
    }

    fn parse_add_sub(&mut self) -> Result<f64, String> {
        let mut lhs = self.parse_mul_div()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some('+') => {
                    self.pos += 1;
                    lhs += self.parse_mul_div()?;
                }
                Some('-') => {
                    self.pos += 1;
                    lhs -= self.parse_mul_div()?;
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_mul_div(&mut self) -> Result<f64, String> {
        let mut lhs = self.parse_unary()?;
        loop {
            self.skip_ws();
            match self.peek() {
                Some('*') => {
                    self.pos += 1;
                    lhs *= self.parse_unary()?;
                }
                Some('/') => {
                    self.pos += 1;
                    let rhs = self.parse_unary()?;
                    if rhs == 0.0 {
                        return Err(format!("division by zero in `{}`", self.s));
                    }
                    lhs /= rhs;
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn parse_unary(&mut self) -> Result<f64, String> {
        self.skip_ws();
        match self.peek() {
            Some('+') => {
                self.pos += 1;
                self.parse_unary()
            }
            Some('-') => {
                self.pos += 1;
                Ok(-self.parse_unary()?)
            }
            _ => self.parse_primary(),
        }
    }

    fn parse_primary(&mut self) -> Result<f64, String> {
        self.skip_ws();
        let mut val = if self.peek() == Some('(') {
            self.pos += 1;
            let v = self.parse_add_sub()?;
            self.skip_ws();
            if self.peek() != Some(')') {
                return Err(format!("unclosed `(` in `{}`", self.s));
            }
            self.pos += 1;
            v
        } else if self
            .peek()
            .is_some_and(|c| c.is_ascii_digit() || c == '.')
        {
            self.parse_number()?
        } else if self
            .peek()
            .is_some_and(|c| c.is_ascii_alphabetic() || c == '_')
        {
            let ident = self.parse_ident();
            self.skip_ws();
            if self.peek() == Some('(') {
                self.pos += 1;
                let arg = self.parse_add_sub()?;
                self.skip_ws();
                if self.peek() != Some(')') {
                    return Err(format!("unclosed call `{ident}(` in `{}`", self.s));
                }
                self.pos += 1;
                match ident.as_str() {
                    "sin" => occt_libm::sin(arg),
                    "cos" => occt_libm::cos(arg),
                    "tan" => arg.tan(),
                    "sqrt" => arg.sqrt(),
                    "abs" => arg.abs(),
                    _ => return Err(format!("unknown function `{ident}` in `{}`", self.s)),
                }
            } else {
                match ident.as_str() {
                    "pi" | "PI" => std::f64::consts::PI,
                    _ => *self
                        .vars
                        .get(&ident)
                        .ok_or_else(|| format!("unknown variable `{ident}` in `{}`", self.s))?,
                }
            }
        } else {
            return Err(format!("unexpected token in `{}` at `{}`", self.s, &self.s[self.pos..]));
        };

        // Optional trailing unit suffix
        let save = self.pos;
        self.skip_ws();
        if self.peek().is_some_and(|c| c.is_ascii_alphabetic()) {
            let unit = self.parse_ident();
            match unit.as_str() {
                "mm" => {}
                "cm" => val *= 10.0,
                "m" => val *= 1000.0,
                "in" => val *= 25.4,
                "deg" => val = val.to_radians(),
                "rad" => {}
                _ => {
                    // Not a recognized unit; rewind so caller handles it.
                    self.pos = save;
                }
            }
        } else {
            self.pos = save;
        }
        Ok(val)
    }

    fn parse_number(&mut self) -> Result<f64, String> {
        let start = self.pos;
        while let Some(c) = self.peek() {
            if c.is_ascii_digit() || c == '.' {
                self.pos += 1;
            } else {
                break;
            }
        }
        if matches!(self.peek(), Some('e' | 'E')) {
            self.pos += 1;
            if matches!(self.peek(), Some('+' | '-')) {
                self.pos += 1;
            }
            while let Some(c) = self.peek() {
                if c.is_ascii_digit() {
                    self.pos += 1;
                } else {
                    break;
                }
            }
        }
        self.s[start..self.pos]
            .parse::<f64>()
            .map_err(|e| format!("bad number in `{}`: {e}", self.s))
    }

    fn parse_ident(&mut self) -> String {
        let start = self.pos;
        while let Some(c) = self.peek() {
            if c.is_ascii_alphanumeric() || c == '_' {
                self.pos += 1;
            } else {
                break;
            }
        }
        self.s[start..self.pos].to_string()
    }
}
