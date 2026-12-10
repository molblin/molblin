//! Headless publication-quality molecule and reaction depiction in typographic points.

mod bonds;
pub mod grid;
#[cfg(feature = "png")]
pub mod png;
pub use grid::{GridCell, GridOptions, render_grid_scene, render_grid_svg};
#[cfg(feature = "png")]
pub use png::{
    PngOptions, render_grid_png, render_molecule_png, render_reaction_png, render_scene_to_png,
};
pub mod scene;
pub mod svg;

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};

use crate::{
    ChemError, ChemResult, ColorRgba, LayoutMetrics, LayoutOptions, Molecule, PointPt, Reaction,
    RectPt, StyleSheet, SubstructureMatch, Vec2Pt,
};

pub use scene::{
    SceneLayer, ScenePrimitive, SceneText, SceneTextSpan, StrokeDash, StrokeStyle, TextAnchor,
    VectorScene, VerticalScript,
};
pub use svg::render_scene_to_svg;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum DepictTheme {
    #[default]
    Light,
    Dark,
    Custom {
        background: Option<ColorRgba>,
        foreground: ColorRgba,
    },
}

impl DepictTheme {
    pub const fn background(self) -> Option<ColorRgba> {
        match self {
            Self::Light => None,
            Self::Dark => Some(ColorRgba::rgb(24, 26, 31)),
            Self::Custom { background, .. } => background,
        }
    }

    pub const fn foreground(self) -> ColorRgba {
        match self {
            Self::Light => ColorRgba::rgb(0, 0, 0),
            Self::Dark => ColorRgba::rgb(236, 239, 244),
            Self::Custom { foreground, .. } => foreground,
        }
    }
}

/// Dense indices within a molecule. In a reaction, indices run consecutively
/// through all reactants, then agents, then products, in their input order.
#[derive(Debug, Default, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct HighlightSpec {
    pub atoms: BTreeMap<usize, ColorRgba>,
    pub bonds: BTreeMap<usize, ColorRgba>,
}

impl HighlightSpec {
    pub fn is_empty(&self) -> bool {
        self.atoms.is_empty() && self.bonds.is_empty()
    }

    pub fn from_atoms(indices: impl IntoIterator<Item = usize>, color: ColorRgba) -> Self {
        Self::default().with_atoms(indices, color)
    }

    pub fn from_bonds(indices: impl IntoIterator<Item = usize>, color: ColorRgba) -> Self {
        Self::default().with_bonds(indices, color)
    }

    pub fn with_atoms(
        mut self,
        indices: impl IntoIterator<Item = usize>,
        color: ColorRgba,
    ) -> Self {
        self.atoms.extend(indices.into_iter().map(|i| (i, color)));
        self
    }

    pub fn with_bonds(
        mut self,
        indices: impl IntoIterator<Item = usize>,
        color: ColorRgba,
    ) -> Self {
        self.bonds.extend(indices.into_iter().map(|i| (i, color)));
        self
    }

    pub fn from_substructure_match(matched: &SubstructureMatch, color: ColorRgba) -> Self {
        Self::default().with_substructure_match(matched, color)
    }

    pub fn from_substructure_matches<'a>(
        matches: impl IntoIterator<Item = &'a SubstructureMatch>,
        color: ColorRgba,
    ) -> Self {
        Self::default().with_substructure_matches(matches, color)
    }

    pub fn with_substructure_match(self, matched: &SubstructureMatch, color: ColorRgba) -> Self {
        self.with_atoms(matched.atoms.iter().copied(), color)
            .with_bonds(matched.bonds.iter().copied(), color)
    }

    pub fn with_substructure_matches<'a>(
        self,
        matches: impl IntoIterator<Item = &'a SubstructureMatch>,
        color: ColorRgba,
    ) -> Self {
        matches.into_iter().fold(self, |spec, matched| {
            spec.with_substructure_match(matched, color)
        })
    }

    fn validate(&self, atom_count: usize, bond_count: usize) -> ChemResult<()> {
        if let Some((&index, _)) = self.atoms.range(atom_count..).next() {
            return Err(ChemError::InvalidAtomIndex { index, atom_count });
        }
        if let Some((&index, _)) = self.bonds.range(bond_count..).next() {
            return Err(ChemError::InvalidBondIndex { index, bond_count });
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DepictOptions {
    pub style: StyleSheet,
    pub theme: DepictTheme,
    pub padding_pt: f64,
    pub show_terminal_carbons: bool,
    pub show_stereo_labels: bool,
    /// Label atoms with the same dense indices used for highlights.
    pub show_atom_indices: bool,
    pub highlights: HighlightSpec,
}

impl Default for DepictOptions {
    fn default() -> Self {
        Self {
            style: StyleSheet::default(),
            theme: DepictTheme::Light,
            padding_pt: 6.,
            show_terminal_carbons: false,
            show_stereo_labels: false,
            show_atom_indices: false,
            highlights: HighlightSpec::default(),
        }
    }
}

impl DepictOptions {
    pub fn validate(&self) -> ChemResult<()> {
        self.style.validate()?;
        if !self.padding_pt.is_finite() || self.padding_pt < 0. {
            return Err(ChemError::ValidationFailed {
                message: "depiction padding must be finite and nonnegative".into(),
            });
        }
        Ok(())
    }
}

fn highlights(molecule: &Molecule, options: &DepictOptions) -> Vec<ScenePrimitive> {
    let colors = &options.highlights;
    let style = &options.style;
    let mut items = Vec::with_capacity(colors.atoms.len() + colors.bonds.len());
    for (&index, &color) in &colors.bonds {
        let bond = &molecule.bonds()[index];
        if let (Some(from), Some(to)) = (
            molecule.atoms()[bond.from].position,
            molecule.atoms()[bond.to].position,
        ) {
            items.push(ScenePrimitive::Line {
                from,
                to,
                stroke: StrokeStyle {
                    color,
                    width_pt: (style.bold_width_pt * 2.5).max(style.fixed_bond_length_pt * 0.22),
                    dash: None,
                },
            });
        }
    }
    for (&index, &color) in &colors.atoms {
        if let Some(center) = molecule.atoms()[index].position {
            items.push(ScenePrimitive::Circle {
                center,
                radius_pt: style.fixed_bond_length_pt * 0.28,
                fill: Some(color),
                stroke: None,
            });
        }
    }
    items
}

pub fn render_molecule_scene(
    molecule: &Molecule,
    options: &DepictOptions,
) -> ChemResult<VectorScene> {
    options.validate()?;
    options
        .highlights
        .validate(molecule.atom_count(), molecule.bond_count())?;
    molecule_scene(molecule, options, 0)
}

/// The atom offset also lets a reaction's index badges identify its highlight targets.
fn molecule_scene(
    molecule: &Molecule,
    options: &DepictOptions,
    atom_offset: usize,
) -> ChemResult<VectorScene> {
    let positioned;
    let molecule = if molecule.atoms().iter().any(|atom| atom.position.is_none()) {
        let style = &options.style;
        positioned = molecule.generate_2d_coords_with(&LayoutOptions {
            metrics: LayoutMetrics {
                bond_length_pt: style.fixed_bond_length_pt,
                chain_angle_deg: style.chain_angle_deg,
                label_font_size_pt: style.atom_label_font.size_pt,
                margin_width_pt: style.margin_width_pt,
            },
            ..Default::default()
        })?;
        &positioned
    } else {
        molecule
    };
    let (atoms, boxes) = scene::atom_labels(molecule, options);
    let (bonds, multi, mut badges) = bonds::build(molecule, options, &boxes);
    scene::add_overlays(
        molecule,
        options,
        &boxes,
        &bonds,
        &multi,
        &mut badges,
        atom_offset,
    );
    scene::finish_scene(
        vec![
            (SceneLayer::Highlights, highlights(molecule, options)),
            (SceneLayer::Bonds, bonds),
            (SceneLayer::MultiCenterBonds, multi),
            (SceneLayer::Atoms, atoms),
            (SceneLayer::Badges, badges),
        ],
        boxes,
        options,
    )
}

pub fn render_molecule_svg(molecule: &Molecule, options: &DepictOptions) -> ChemResult<String> {
    Ok(render_scene_to_svg(&render_molecule_scene(
        molecule, options,
    )?))
}

struct Participant {
    scene: VectorScene,
    atom_offset: usize,
}

/// Keep the paint order shared across all participants and reaction marks.
#[derive(Default)]
struct CompositeDrawing {
    boxes: BTreeMap<usize, RectPt>,
    // One entry per layer, including empty layers.
    primitives: [Vec<ScenePrimitive>; 5],
}

fn ordered_layers(primitives: [Vec<ScenePrimitive>; 5]) -> Vec<(SceneLayer, Vec<ScenePrimitive>)> {
    [
        SceneLayer::Highlights,
        SceneLayer::Bonds,
        SceneLayer::MultiCenterBonds,
        SceneLayer::Atoms,
        SceneLayer::Badges,
    ]
    .into_iter()
    .zip(primitives)
    .collect()
}

impl CompositeDrawing {
    fn place(&mut self, participant: Participant, left: f64, center_y: f64) {
        let tile = participant.scene;
        let offset = Vec2Pt::new(left, center_y - tile.height_pt * 0.5);
        for (index, mut rect) in tile.atom_label_boxes {
            rect.min += offset;
            rect.max += offset;
            self.boxes.insert(participant.atom_offset + index, rect);
        }
        for (layer, primitives) in tile.layers {
            for mut primitive in primitives {
                primitive.translate(offset);
                self.primitives[layer as usize].push(primitive);
            }
        }
    }

    fn side(&mut self, participants: Vec<Participant>, mut x: f64, options: &DepictOptions) -> f64 {
        let font = &options.style.caption_font;
        let gap = options.style.fixed_bond_length_pt * 0.45;
        for (i, participant) in participants.into_iter().enumerate() {
            if i > 0 {
                let mut plus = ScenePrimitive::Text(scene::plain_text(
                    PointPt::ZERO,
                    TextAnchor::Start,
                    "+",
                    font,
                    options.theme.foreground(),
                ));
                if let Some(bounds) = plus.paint_bounds() {
                    plus.translate(Vec2Pt::new(x + gap - bounds.min.x, -bounds.center().y));
                    x += 2. * gap + bounds.width();
                }
                self.primitives[SceneLayer::Atoms as usize].push(plus);
            }
            let width = participant.scene.width_pt;
            self.place(participant, x, 0.);
            x += width;
        }
        x
    }

    fn arrow(&mut self, from: f64, to: f64, options: &DepictOptions) {
        let length = options.style.fixed_bond_length_pt;
        let color = options.theme.foreground();
        let tip = PointPt::new(to, 0.);
        let base = to - 0.42 * length;
        let bonds = &mut self.primitives[SceneLayer::Bonds as usize];
        bonds.push(ScenePrimitive::Line {
            from: PointPt::new(from, 0.),
            to: PointPt::new(base, 0.),
            stroke: StrokeStyle {
                color,
                width_pt: options.style.line_width_pt,
                dash: None,
            },
        });
        bonds.push(ScenePrimitive::Polygon {
            points: vec![
                tip,
                PointPt::new(base, -0.14 * length),
                PointPt::new(base, 0.14 * length),
            ],
            fill: color,
            stroke: None,
        });
    }
}

pub fn render_reaction_scene(
    reaction: &Reaction,
    options: &DepictOptions,
) -> ChemResult<VectorScene> {
    options.validate()?;
    let mut drawing = CompositeDrawing::default();
    let (mut atom_offset, mut bond_offset) = (0, 0);
    let mut component_options = options.clone();
    component_options.padding_pt = 0.;
    let mut tiles = |participants: &[Molecule]| -> ChemResult<Vec<Participant>> {
        participants
            .iter()
            .map(|molecule| {
                let atoms = atom_offset..atom_offset + molecule.atom_count();
                let bonds = bond_offset..bond_offset + molecule.bond_count();
                component_options.highlights = HighlightSpec {
                    atoms: options
                        .highlights
                        .atoms
                        .range(atoms.clone())
                        .map(|(&i, &c)| (i - atoms.start, c))
                        .collect(),
                    bonds: options
                        .highlights
                        .bonds
                        .range(bonds.clone())
                        .map(|(&i, &c)| (i - bonds.start, c))
                        .collect(),
                };
                atom_offset = atoms.end;
                bond_offset = bonds.end;
                let scene = molecule_scene(molecule, &component_options, atoms.start)?;
                Ok(Participant {
                    scene,
                    atom_offset: atoms.start,
                })
            })
            .collect()
    };
    let reactants = tiles(reaction.reactants())?;
    let agents = tiles(reaction.agents())?;
    let products = tiles(reaction.products())?;
    options.highlights.validate(atom_offset, bond_offset)?;
    if !reaction.is_empty() {
        let unit = options.style.fixed_bond_length_pt;
        let gap = 0.55 * unit;
        let left = drawing.side(reactants, 0., options) + gap;
        let arrow_width = agents
            .iter()
            .map(|a| a.scene.width_pt + 2. * gap)
            .fold(2.5 * unit, f64::max);
        drawing.arrow(left, left + arrow_width, options);
        let mut top = -gap;
        for agent in agents.into_iter().rev() {
            let (w, h) = (agent.scene.width_pt, agent.scene.height_pt);
            top -= h;
            drawing.place(agent, left + (arrow_width - w) * 0.5, top + h * 0.5);
            top -= gap;
        }
        drawing.side(products, left + arrow_width + gap, options);
    }
    let layers = ordered_layers(drawing.primitives);
    scene::finish_scene(layers, drawing.boxes, options)
}

pub fn render_reaction_svg(reaction: &Reaction, options: &DepictOptions) -> ChemResult<String> {
    Ok(render_scene_to_svg(&render_reaction_scene(
        reaction, options,
    )?))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{BondOrder, MolBuilder};

    #[test]
    fn coordinate_generation_is_stateless_and_uses_publication_metrics() -> ChemResult<()> {
        let mut builder = MolBuilder::new();
        let a = builder.add_element(6)?;
        let b = builder.add_element(6)?;
        builder.add_bond_with_order(a, b, BondOrder::Single);
        for partial in [false, true] {
            if partial {
                builder.atom_mut(a).unwrap().position = Some(PointPt::new(200., -35.));
            }
            let mol = builder.clone().build()?;
            let original = mol.clone();
            let mut options = DepictOptions::default();
            options.style.fixed_bond_length_pt = 29.;
            let scene = mol.to_scene(&options)?;
            let (from, to) = scene
                .layers
                .iter()
                .find_map(|(layer, items)| match (layer, items.as_slice()) {
                    (SceneLayer::Bonds, [ScenePrimitive::Line { from, to, .. }]) => {
                        Some((*from, *to))
                    }
                    _ => None,
                })
                .unwrap();
            assert!((from.distance_to(to) - 29.).abs() < 1e-9);
            assert_eq!(mol, original);
        }
        builder.atom_mut(b).unwrap().position = Some(PointPt::new(210., -35.));
        let scene = builder.build()?.to_scene(&Default::default())?;
        let ScenePrimitive::Line { from, to, .. } = &scene.layers[1].1[0] else {
            panic!("expected C–C bond")
        };
        assert!((from.distance_to(*to) - 10.).abs() < 1e-9);
        Ok(())
    }

    #[test]
    fn empty_drawings_and_padding() -> ChemResult<()> {
        let molecule = MolBuilder::new().build()?;
        let reaction = Reaction::default();
        for padding_pt in [0., 6.] {
            let opts = DepictOptions {
                padding_pt,
                ..Default::default()
            };
            for scene in [molecule.to_scene(&opts)?, reaction.to_scene(&opts)?] {
                assert!(scene.width_pt.is_finite() && scene.width_pt > 0.);
                assert!(scene.height_pt.is_finite() && scene.height_pt > 0.);
                assert!(scene.layers.iter().all(|(_, items)| items.is_empty()));
                let svg = render_scene_to_svg(&scene);
                assert!(svg.contains("<svg") && svg.trim_end().ends_with("</svg>"));
                assert!(!svg.contains("NaN"));
            }
        }
        for padding_pt in [-1., f64::NAN, f64::INFINITY] {
            assert!(matches!(
                reaction.to_scene(&DepictOptions {
                    padding_pt,
                    ..Default::default()
                }),
                Err(ChemError::ValidationFailed { .. })
            ));
        }
        Ok(())
    }

    #[test]
    fn highlight_layers_indices_and_sizes() -> ChemResult<()> {
        let mol = Molecule::from_smiles("CO")?;
        let c = ColorRgba::rgba(100, 120, 140, 90);
        let options = DepictOptions {
            highlights: HighlightSpec::from_atoms([1], c).with_bonds([0], c),
            ..Default::default()
        };
        let scene = mol.to_scene(&options)?;
        assert_eq!(
            scene.layers.iter().map(|(l, _)| *l).collect::<Vec<_>>(),
            vec![
                SceneLayer::Highlights,
                SceneLayer::Bonds,
                SceneLayer::MultiCenterBonds,
                SceneLayer::Atoms,
                SceneLayer::Badges
            ]
        );
        assert!(
            matches!(scene.layers[0].1.as_slice(),[ScenePrimitive::Line{stroke,..},ScenePrimitive::Circle{radius_pt,fill:Some(color),..}] if stroke.color == c && stroke.width_pt == options.style.bold_width_pt * 2.5 && *radius_pt == options.style.fixed_bond_length_pt * 0.28 && *color == c)
        );
        let svg = render_scene_to_svg(&scene);
        assert!(svg.contains("stroke-linecap=\"round\""));
        assert!(matches!(
            mol.to_scene(&DepictOptions {
                highlights: HighlightSpec::from_bonds([1], c),
                ..Default::default()
            }),
            Err(ChemError::InvalidBondIndex {
                index: 1,
                bond_count: 1
            })
        ));
        assert!(matches!(
            mol.to_scene(&DepictOptions {
                highlights: HighlightSpec::from_atoms([2], c),
                ..Default::default()
            }),
            Err(ChemError::InvalidAtomIndex {
                index: 2,
                atom_count: 2
            })
        ));
        Ok(())
    }

    #[test]
    fn reaction_composes_participants_in_order_on_a_shared_axis() -> ChemResult<()> {
        let reaction = Reaction::from_smiles("CC(=O)O.OCC>[H+]>CC(=O)OCC.O")?;
        let scene = reaction.to_scene(&Default::default())?;
        let atoms = &scene.layers[3].1;
        let pluses: Vec<_> = atoms
            .iter()
            .filter_map(|p| match p {
                ScenePrimitive::Text(t)
                    if t.spans.iter().any(|s| s.text == "+") && t.spans.len() == 1 =>
                {
                    Some(t.bounds.center())
                }
                _ => None,
            })
            .collect();
        assert_eq!(pluses.len(), 2);
        let arrow = scene.layers[1]
            .1
            .iter()
            .find_map(|p| match p {
                ScenePrimitive::Polygon { points, .. } => Some(points),
                _ => None,
            })
            .unwrap();
        assert!(pluses[0].x < arrow[1].x && pluses[1].x > arrow[0].x);
        assert!((pluses[0].y - arrow[0].y).abs() < 1e-9 && (pluses[1].y - arrow[0].y).abs() < 1e-9);
        let agent = scene.atom_label_boxes[&7];
        assert!(agent.max.y < arrow[0].y && agent.max.x < arrow[1].x && agent.min.x > pluses[0].x);
        assert!(
            scene
                .layers
                .iter()
                .flat_map(|(_, ps)| ps.iter())
                .filter_map(ScenePrimitive::paint_bounds)
                .all(|r| r.min.x >= 0.
                    && r.min.y >= 0.
                    && r.max.x <= scene.width_pt
                    && r.max.y <= scene.height_pt)
        );
        assert_eq!(reaction.to_svg()?, render_scene_to_svg(&scene));
        Ok(())
    }

    #[test]
    fn wide_and_stacked_agents_expand_arrow_and_preserve_highlights() -> ChemResult<()> {
        let reaction = Reaction::from_smiles("C>CCCCCCCCCCCCCC.O>C")?;
        let color = ColorRgba::rgb(0, 200, 255);
        let options = DepictOptions {
            highlights: HighlightSpec::from_atoms([0, 15, 16], color),
            ..Default::default()
        };
        let scene = reaction.to_scene(&options)?;
        assert_eq!(scene.layers[0].1.len(), 3);
        let indexed = reaction.to_scene(&DepictOptions {
            show_atom_indices: true,
            ..options.clone()
        })?;
        let labels: std::collections::BTreeSet<_> = indexed.layers[4]
            .1
            .iter()
            .filter_map(|p| match p {
                ScenePrimitive::Text(t) => t.spans.first()?.text.parse::<usize>().ok(),
                _ => None,
            })
            .collect();
        assert_eq!(labels, (0..17).collect());
        let agent = &reaction.agents()[0];
        let agent_width = agent
            .to_scene(&DepictOptions {
                padding_pt: 0.,
                ..Default::default()
            })?
            .width_pt;
        assert!(
            scene.layers[1]
                .1
                .iter()
                .any(|p| matches!(p,ScenePrimitive::Line{from,to,..} if to.x-from.x>agent_width))
        );
        assert!(scene.atom_label_boxes[&15].max.y < scene.atom_label_boxes[&0].min.y);
        Ok(())
    }
}
