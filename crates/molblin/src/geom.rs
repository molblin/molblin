//! Two-dimensional molecular geometry in typographic points (FR-5.1.2.1).

use std::ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign};

use serde::{Deserialize, Serialize};

/// A position in the molecular coordinate system.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct PointPt {
    pub x: f64,
    pub y: f64,
}

impl PointPt {
    pub const ZERO: Self = Self::new(0.0, 0.0);

    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    pub fn distance_squared_to(self, other: Self) -> f64 {
        (self - other).length_squared()
    }

    pub fn distance_to(self, other: Self) -> f64 {
        (self - other).length()
    }

    pub fn midpoint(self, other: Self) -> Self {
        Self::new(self.x.midpoint(other.x), self.y.midpoint(other.y))
    }

    /// Linearly interpolates between points, extrapolating if `t` is outside [0, 1].
    pub fn lerp(self, other: Self, t: f64) -> Self {
        fn interpolate(a: f64, b: f64, t: f64) -> f64 {
            if t == 1.0 {
                b
            } else if a.is_sign_negative() != b.is_sign_negative() {
                // The difference between opposite-sign coordinates may overflow.
                a * (1.0 - t) + b * t
            } else {
                (b - a).mul_add(t, a)
            }
        }
        Self::new(
            interpolate(self.x, other.x, t),
            interpolate(self.y, other.y, t),
        )
    }

    pub fn rotate_around(self, origin: Self, angle_rad: f64) -> Self {
        origin + (self - origin).rotate(angle_rad)
    }

    pub const fn to_vec2(self) -> Vec2Pt {
        Vec2Pt::new(self.x, self.y)
    }
}

impl Add<Vec2Pt> for PointPt {
    type Output = Self;
    fn add(self, rhs: Vec2Pt) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y)
    }
}

impl Sub<Vec2Pt> for PointPt {
    type Output = Self;
    fn sub(self, rhs: Vec2Pt) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y)
    }
}

impl Sub for PointPt {
    type Output = Vec2Pt;
    fn sub(self, rhs: Self) -> Vec2Pt {
        Vec2Pt::new(self.x - rhs.x, self.y - rhs.y)
    }
}

impl AddAssign<Vec2Pt> for PointPt {
    fn add_assign(&mut self, rhs: Vec2Pt) {
        *self = *self + rhs;
    }
}

impl SubAssign<Vec2Pt> for PointPt {
    fn sub_assign(&mut self, rhs: Vec2Pt) {
        *self = *self - rhs;
    }
}

/// A displacement in molecular coordinates.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct Vec2Pt {
    pub x: f64,
    pub y: f64,
}

impl Vec2Pt {
    pub const ZERO: Self = Self::new(0.0, 0.0);
    pub const X: Self = Self::new(1.0, 0.0);
    pub const Y: Self = Self::new(0.0, 1.0);

    pub const fn new(x: f64, y: f64) -> Self {
        Self { x, y }
    }

    pub fn from_angle(angle_rad: f64) -> Self {
        let (sin, cos) = angle_rad.sin_cos();
        Self::new(cos, sin)
    }

    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite()
    }

    pub fn length_squared(self) -> f64 {
        self.dot(self)
    }

    pub fn length(self) -> f64 {
        self.x.hypot(self.y)
    }

    pub fn normalize(self) -> Option<Self> {
        let len = self.length();
        if !self.is_finite() || len == 0.0 || !len.is_finite() {
            return None;
        }
        if len.is_subnormal() {
            // Scale first so rounding a subnormal length does not distort the direction.
            let scaled = self / self.x.abs().max(self.y.abs());
            return Some(scaled / scaled.length());
        }
        Some(self / len)
    }

    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y
    }

    pub fn cross(self, other: Self) -> f64 {
        self.x * other.y - self.y * other.x
    }

    pub const fn perp(self) -> Self {
        Self::new(-self.y, self.x)
    }

    pub fn angle(self) -> f64 {
        self.y.atan2(self.x)
    }

    pub fn rotate(self, angle_rad: f64) -> Self {
        let (sin, cos) = angle_rad.sin_cos();
        Self::new(self.x * cos - self.y * sin, self.x * sin + self.y * cos)
    }

    pub fn scale(self, factor: f64) -> Self {
        self * factor
    }

    pub const fn to_point(self) -> PointPt {
        PointPt::new(self.x, self.y)
    }
}

impl Add for Vec2Pt {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.x + rhs.x, self.y + rhs.y)
    }
}

impl Sub for Vec2Pt {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.x - rhs.x, self.y - rhs.y)
    }
}

impl Neg for Vec2Pt {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.x, -self.y)
    }
}

impl Mul<f64> for Vec2Pt {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Self::new(self.x * rhs, self.y * rhs)
    }
}

impl Mul<Vec2Pt> for f64 {
    type Output = Vec2Pt;
    fn mul(self, rhs: Vec2Pt) -> Vec2Pt {
        rhs * self
    }
}

impl Div<f64> for Vec2Pt {
    type Output = Self;
    fn div(self, rhs: f64) -> Self {
        Self::new(self.x / rhs, self.y / rhs)
    }
}

impl AddAssign for Vec2Pt {
    fn add_assign(&mut self, rhs: Self) {
        *self = *self + rhs;
    }
}

impl SubAssign for Vec2Pt {
    fn sub_assign(&mut self, rhs: Self) {
        *self = *self - rhs;
    }
}

impl MulAssign<f64> for Vec2Pt {
    fn mul_assign(&mut self, rhs: f64) {
        *self = *self * rhs;
    }
}

impl DivAssign<f64> for Vec2Pt {
    fn div_assign(&mut self, rhs: f64) {
        *self = *self / rhs;
    }
}

/// An axis-aligned bounding rectangle with inclusive edges.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct RectPt {
    pub min: PointPt,
    pub max: PointPt,
}

impl RectPt {
    pub fn from_min_max(a: PointPt, b: PointPt) -> Self {
        Self {
            min: PointPt::new(a.x.min(b.x), a.y.min(b.y)),
            max: PointPt::new(a.x.max(b.x), a.y.max(b.y)),
        }
    }

    pub fn from_points(a: PointPt, b: PointPt) -> Self {
        Self::from_min_max(a, b)
    }

    pub const fn from_point(p: PointPt) -> Self {
        Self { min: p, max: p }
    }

    pub fn from_center_size(center: PointPt, width: f64, height: f64) -> Self {
        let half_size = Vec2Pt::new(width.abs() / 2.0, height.abs() / 2.0);
        Self {
            min: center - half_size,
            max: center + half_size,
        }
    }

    pub fn from_iter_points<I: IntoIterator<Item = PointPt>>(points: I) -> Option<Self> {
        let mut points = points.into_iter();
        let first = points.next()?;
        Some(points.fold(Self::from_point(first), Self::union_point))
    }

    pub fn width(self) -> f64 {
        self.max.x - self.min.x
    }

    pub fn height(self) -> f64 {
        self.max.y - self.min.y
    }

    pub fn center(self) -> PointPt {
        self.min.midpoint(self.max)
    }

    pub fn is_finite(self) -> bool {
        self.min.is_finite() && self.max.is_finite()
    }

    pub fn contains_point(self, p: PointPt) -> bool {
        self.min.x <= p.x && p.x <= self.max.x && self.min.y <= p.y && p.y <= self.max.y
    }

    pub fn intersects(self, other: Self) -> bool {
        self.min.x <= other.max.x
            && other.min.x <= self.max.x
            && self.min.y <= other.max.y
            && other.min.y <= self.max.y
    }

    pub fn union(self, other: Self) -> Self {
        Self {
            min: PointPt::new(self.min.x.min(other.min.x), self.min.y.min(other.min.y)),
            max: PointPt::new(self.max.x.max(other.max.x), self.max.y.max(other.max.y)),
        }
    }

    pub fn union_point(self, p: PointPt) -> Self {
        self.union(Self::from_point(p))
    }

    pub fn expand(self, margin: f64) -> Self {
        self.expand_xy(margin, margin)
    }

    pub fn expand_xy(self, dx: f64, dy: f64) -> Self {
        fn expand_axis(min: f64, max: f64, delta: f64) -> (f64, f64) {
            let low = min - delta;
            let high = max + delta;
            if low > high {
                let center = min.midpoint(max);
                (center, center)
            } else {
                (low, high)
            }
        }
        let (left, right) = expand_axis(self.min.x, self.max.x, dx);
        let (bottom, top) = expand_axis(self.min.y, self.max.y, dy);
        Self {
            min: PointPt::new(left, bottom),
            max: PointPt::new(right, top),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

    fn near(actual: f64, expected: f64) {
        assert!((actual - expected).abs() < 1e-12, "{actual} != {expected}");
    }

    #[test]
    fn point_translation_and_conversion() {
        let p = PointPt::new(-1.0, 2.0);
        let offset = Vec2Pt::new(3.0, 4.0);
        let q = PointPt::new(2.0, 6.0);
        assert_eq!(p + offset, q);
        assert_eq!(q - p, offset);
        assert_eq!(q - offset, p);
        let mut translated = p;
        translated += offset;
        assert_eq!(translated, q);
        translated -= offset;
        assert_eq!(translated, p);
        assert_eq!(p.to_vec2().to_point(), p);
        assert_eq!(PointPt::default(), PointPt::ZERO);
    }

    #[test]
    fn distances_interpolation_and_rotation() {
        let p = PointPt::new(1.0, 2.0);
        let q = PointPt::new(4.0, 6.0);
        assert_eq!(p.distance_squared_to(q), 25.0);
        assert_eq!(p.distance_to(q), 5.0);
        assert_eq!(p.midpoint(q), PointPt::new(2.5, 4.0));
        assert_eq!(p.lerp(q, 0.0), p);
        assert_eq!(p.lerp(q, 1.0), q);
        assert_eq!(p.lerp(q, 0.25), PointPt::new(1.75, 3.0));
        assert_eq!(p.lerp(q, 2.0), PointPt::new(7.0, 10.0));
        let rotated = q.rotate_around(p, FRAC_PI_2);
        near(rotated.x, -3.0);
        near(rotated.y, 5.0);
        let large = PointPt::new(f64::MAX, -f64::MAX);
        assert_eq!(large.midpoint(large), large);
        assert_eq!(
            large.lerp(PointPt::new(-large.x, -large.y), 0.5),
            PointPt::ZERO
        );
    }

    #[test]
    fn vector_arithmetic() {
        let v = Vec2Pt::new(2.0, -3.0);
        let w = Vec2Pt::new(1.0, 5.0);
        assert_eq!(v + w, Vec2Pt::new(3.0, 2.0));
        assert_eq!(v - w, Vec2Pt::new(1.0, -8.0));
        assert_eq!(-v, Vec2Pt::new(-2.0, 3.0));
        assert_eq!(2.0 * v, Vec2Pt::new(4.0, -6.0));
        assert_eq!(v.scale(2.0), 2.0 * v);
        assert_eq!(v / 2.0, Vec2Pt::new(1.0, -1.5));
        let mut adjusted = v;
        adjusted += w;
        assert_eq!(adjusted, v + w);
        adjusted -= w;
        assert_eq!(adjusted, v);
        adjusted *= 2.0;
        assert_eq!(adjusted, v * 2.0);
        adjusted /= 2.0;
        assert_eq!(adjusted, v);
        assert_eq!(Vec2Pt::default(), Vec2Pt::ZERO);
    }

    #[test]
    fn vector_magnitude_and_direction() {
        let v = Vec2Pt::new(-3.0, 4.0);
        assert_eq!(v.length_squared(), 25.0);
        assert_eq!(v.length(), 5.0);
        assert_eq!(v.normalize(), Some(Vec2Pt::new(-0.6, 0.8)));
        assert_eq!(v.dot(Vec2Pt::Y), 4.0);
        assert_eq!(v.perp(), Vec2Pt::new(-4.0, -3.0));
        assert_eq!(v.dot(v.perp()), 0.0);
        assert_eq!(v.cross(v.perp()), 25.0);
        assert_eq!(v.perp().cross(v), -25.0);
        let dir = Vec2Pt::from_angle(-FRAC_PI_4);
        near(dir.angle(), -FRAC_PI_4);
        near(dir.length(), 1.0);
        let rotated = Vec2Pt::X.rotate(-FRAC_PI_2);
        near(rotated.x, 0.0);
        near(rotated.y, -1.0);
        assert_eq!(Vec2Pt::X.normalize(), Some(Vec2Pt::X));
        let smallest = f64::from_bits(1);
        let diagonal = Vec2Pt::new(smallest, -smallest).normalize().unwrap();
        near(diagonal.length(), 1.0);
        near(diagonal.angle(), -FRAC_PI_4);
        assert_eq!(Vec2Pt::ZERO.normalize(), None);
        assert_eq!(Vec2Pt::new(f64::MAX, f64::MAX).normalize(), None);
        assert_eq!(
            Vec2Pt::new(f64::MIN_POSITIVE, 0.0).normalize(),
            Some(Vec2Pt::X)
        );
        assert_eq!(Vec2Pt::new(f64::MAX, 0.0).normalize(), Some(Vec2Pt::X));
    }

    #[test]
    fn finite_checks_cover_each_component() {
        assert!(PointPt::ZERO.is_finite());
        assert!(Vec2Pt::ZERO.is_finite());
        assert!(RectPt::default().is_finite());
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for v in [Vec2Pt::new(value, 1.0), Vec2Pt::new(1.0, value)] {
                assert!(!v.is_finite());
                assert_eq!(v.normalize(), None);
                let p = v.to_point();
                assert!(!p.is_finite());
                assert!(
                    !RectPt {
                        min: p,
                        max: PointPt::ZERO
                    }
                    .is_finite()
                );
                assert!(
                    !RectPt {
                        min: PointPt::ZERO,
                        max: p
                    }
                    .is_finite()
                );
            }
        }
    }

    #[test]
    fn rectangles_canonicalize_and_bound_points() {
        let p = PointPt::new(5.0, -2.0);
        let q = PointPt::new(1.0, 4.0);
        let r = RectPt::from_min_max(p, q);
        assert_eq!(r.min, PointPt::new(1.0, -2.0));
        assert_eq!(r.max, PointPt::new(5.0, 4.0));
        assert_eq!(r, RectPt::from_points(q, p));
        assert_eq!(r.width(), 4.0);
        assert_eq!(r.height(), 6.0);
        assert_eq!(r.center(), PointPt::new(3.0, 1.0));
        assert_eq!(r, RectPt::from_center_size(r.center(), -4.0, -6.0));
        assert_eq!(RectPt::from_iter_points([]), None);
        assert_eq!(RectPt::from_iter_points([p]), Some(RectPt::from_point(p)));
        assert_eq!(RectPt::from_iter_points([q, r.center(), p]), Some(r));
    }

    #[test]
    fn inclusive_bounds_and_union() {
        let r = RectPt::from_points(PointPt::ZERO, PointPt::new(4.0, 2.0));
        for p in [r.min, r.center(), r.max] {
            assert!(r.contains_point(p));
            assert!(r.intersects(RectPt::from_point(p)));
        }
        let p = PointPt::new(-2.0, 3.0);
        assert!(!r.contains_point(p));
        assert!(!RectPt::from_point(p).intersects(r));
        let edge = RectPt::from_points(PointPt::new(4.0, 0.5), PointPt::new(6.0, 1.5));
        assert!(edge.intersects(r));
        assert!(r.intersects(edge));
        let extra = RectPt::from_points(p, PointPt::new(6.0, 1.0));
        assert_eq!(
            r.union(extra),
            RectPt::from_points(PointPt::new(-2.0, 0.0), PointPt::new(6.0, 3.0))
        );
        assert_eq!(
            r.union_point(p),
            RectPt::from_points(PointPt::new(-2.0, 0.0), PointPt::new(4.0, 3.0))
        );
    }

    #[test]
    fn expansion_clamps_axes_independently() {
        let r = RectPt::from_points(PointPt::new(2.0, 4.0), PointPt::new(6.0, 10.0));
        assert_eq!(
            r.expand(2.0),
            RectPt::from_points(PointPt::new(0.0, 2.0), PointPt::new(8.0, 12.0))
        );
        assert_eq!(
            r.expand(-1.0),
            RectPt::from_points(PointPt::new(3.0, 5.0), PointPt::new(5.0, 9.0))
        );
        assert_eq!(
            r.expand_xy(-4.0, 1.0),
            RectPt::from_points(PointPt::new(4.0, 3.0), PointPt::new(4.0, 11.0))
        );
        assert_eq!(
            r.expand_xy(0.0, -4.0),
            RectPt::from_points(PointPt::new(2.0, 7.0), PointPt::new(6.0, 7.0))
        );
        assert_eq!(r.expand(-10.0), RectPt::from_point(r.center()));
        assert_eq!(r.expand(0.0), r);
    }

    #[test]
    fn geometry_round_trips_through_json() -> serde_json::Result<()> {
        let p = PointPt::new(-1.25, 2.0);
        let shapes = (p, p.to_vec2(), RectPt::from_points(PointPt::ZERO, p));
        let json = serde_json::to_string(&shapes)?;
        assert_eq!(
            serde_json::from_str::<(PointPt, Vec2Pt, RectPt)>(&json)?,
            shapes
        );
        Ok(())
    }
}
