use std::{thread, time::Duration};

const GRAVITY: ComplexFloat = ComplexFloat::new(0.0,-1.0);
const VISCOSITY: f32 = 3.0;
const PRESSURE: f32 = 3.0;
const TIME_STEP: f32 = 0.01;
const DENSITY_RADIUS: f32 = 0.5;
const DENSITY_THRESHOLD: f32 = 1.0;
const COHESION:f32 = 3.0;
const DRAWINGSTEP: u64 = 1;
const FRICTION_FACTOR: f32 = 5.0;
const WAITTICK: u64 = 1;
const MIN_QUANTITY: f32 = 0.0001;
const RANDOM_FACTOR: f32 = 0.5;

#[derive(Clone, Copy)]
struct BorderHit {
    vector: ComplexFloat, // AX (desplazamiento desde A hasta el borde)
    point: ComplexFloat,  // X (posición exacta sobre el borde)
    normal: ComplexFloat, // vector normal unitario hacia afuera
}

#[derive(Clone, Copy)]
struct ComplexFloat {
    rea: f32,
    ima: f32
}

impl ComplexFloat {
    const fn new(rea: f32, ima: f32) -> Self { Self {rea, ima} }

    const fn zero() -> Self { Self { rea: 0.0, ima: 0.0 } }

    /// Returns a scaled copy without mutating `self`.
    fn scaled(&self, factor: f32) -> Self {
        Self::new(self.rea * factor, self.ima * factor)
    }

    /// Returns a unit-length copy, or `None` if `self` is zero.
    fn normalized(&self) -> Option<Self> {
        let mag = self.magnitude();
        if mag == 0.0 {
            None
        } else {
            Some(self.scaled(1.0 / mag))
        }
    }

    fn difference(minuend: &Self, subtrahend: &Self) -> Self {
        Self {
            rea: minuend.rea - subtrahend.rea,
            ima: minuend.ima - subtrahend.ima
        }
    }

    fn magnitude(&self) -> f32 {
        (self.rea * self.rea + self.ima * self.ima).sqrt()
    }

    fn add(&mut self, other: &Self) {
        if (other.rea.abs()>MIN_QUANTITY) {
            self.rea += other.rea;
        }
        if (other.ima.abs()>MIN_QUANTITY) {
            self.ima += other.ima;
        }
    }
    fn add_scaled(&mut self, other: &Self, factor: f32) {
        if factor.abs()<MIN_QUANTITY {
            return;
        }
        let rea_scaled = other.rea * factor;
        let ima_scaled = other.ima * factor;

        if rea_scaled.abs()>MIN_QUANTITY
        {
            self.rea += rea_scaled
        }
        if ima_scaled.abs()>MIN_QUANTITY
        {
        self.ima += ima_scaled;
        }
    }

    fn subtract(&mut self, other: &Self) {
        self.rea -= other.rea;
        self.ima -= other.ima;
    }

    fn inverse(&mut self) {
        self.rea = -self.rea;
        self.ima = -self.ima;
    }

    fn scale(&mut self, factor: f32) {
        self.rea *= factor;
        self.ima *= factor;
    }

    fn is_zero(&self) -> bool {
        self.rea == 0.0 && self.ima == 0.0
    }

    fn quadrant(&self) -> u8 {
        let x_in_quadrant: f32 =self.rea-self.rea.trunc();
        let y_in_quadrant: f32 =self.ima-self.ima.trunc();
        let x_sign = if x_in_quadrant >= 0.5 { true } else { false };
        let y_sign = if y_in_quadrant >= 0.5 { true } else { false };
        if x_in_quadrant == 0.5 || y_in_quadrant == 0.5 {
            return ScreenQuadrant::CENTER;
        }
        match (x_sign, y_sign) {
            (true, true) => ScreenQuadrant::UPPERRIGHT,
            (true, false) => ScreenQuadrant::LOWERRIGHT,
            (false, true) => ScreenQuadrant::UPPERLEFT,
            (false, false) => ScreenQuadrant::LOWERLEFT,
            _ => ScreenQuadrant::CENTER,
        }

    }

    fn position_in_grid(&self) -> (usize, usize) {
        (self.rea as usize, self.ima as usize)
    }

    fn axis_slab(pos: f32, dir: f32, half: f32) -> (f32, f32) {
        if dir == 0.0 {
            return (f32::INFINITY, f32::NEG_INFINITY);
        }
        let t1 = (half - pos) / dir;
        let t2 = (-half - pos) / dir;
        if dir > 0.0 { (t1, t2) } else { (t2, t1) }
    }

    fn opposite_border_hit_along(center: &Self,point: &Self,side: f32,direction: &Self) -> Option<BorderHit> {
        let dir = direction.normalized()?;
        let d = Self::difference(point, center);
        let h = side * 0.5;

        let (_, tx_neg) = Self::axis_slab(d.rea, dir.rea, h);
        let (_, ty_neg) = Self::axis_slab(d.ima, dir.ima, h);

        // El choque en sentido contrario es el t negativo más cercano a 0 (el máximo).
        let (t_star, normal) = if tx_neg >= ty_neg {
            (tx_neg, Self::new(-dir.rea.signum(), 0.0))
        } else {
            (ty_neg, Self::new(0.0, -dir.ima.signum()))
        };

        let vector = dir.scaled(t_star);
        let hit_point = Self::new(point.rea + vector.rea, point.ima + vector.ima);

        Some(BorderHit {
            vector,
            point: hit_point,
            normal,
        })
    }

    fn radial_border_hit(
        center: &Self,
        point: &Self,
        side: f32,
    ) -> Option<BorderHit> {
        let inward_dir = Self::difference(center, point);
        Self::opposite_border_hit_along(center, point, side, &inward_dir)
    }

    fn dot(a: &Self, b: &Self) -> f32 {
        a.rea * b.rea + a.ima * b.ima
    }

    fn direction_normalized(to: &Self, from: &Self) -> Option<Self> {
        let mut direction = Self::difference(&to, &from);
        direction.normalized()
    }

    fn is_far_away(one: &Self, other: &Self, limit: f32) -> bool {
        let dx = one.rea - other.rea;
        let dy = one.ima - other.ima;
        dx.abs() > limit || dy.abs() > limit
    }

    fn reflect(&mut self, normal: &Self,resubstitution: f32) {
        let k = (1.0+resubstitution) * Self::dot(&self, &normal);
        self.rea -= k * normal.rea;
        self.ima -= k * normal.ima;
    }

}

#[derive(Clone, Copy)]
struct Particle {
    position: ComplexFloat,
    velocity: ComplexFloat,
    force: ComplexFloat,
    density: f32,
    anchored: bool,
    original_character: Option<char>
}

impl Particle {
    fn new(position: ComplexFloat, velocity: ComplexFloat, force: ComplexFloat, density: f32, anchored: bool) -> Self {
        Self { position, velocity, force, density, anchored, original_character: None }
    }

    fn new_static(position: ComplexFloat, anchored: bool) -> Self {
        Self {
            position,
            velocity: ComplexFloat::zero(),
            force: ComplexFloat::zero(),
            density: 0.0,
            anchored: anchored,
            original_character: None
        }
    }

    fn distance_vector(to: &Self, from: &Self) -> ComplexFloat {
        return ComplexFloat::difference(&from.position, &to.position)
    }

    fn is_far_away_cartesian(one: &Self, other: &Self, limit: f32) -> bool {
        ComplexFloat::is_far_away(&one.position, &other.position, limit)
    }

    fn direction_vector(to: &Self, from: &Self) -> ComplexFloat {
        let mut direction = Particle::distance_vector(&to, &from);
        let magnitude = direction.magnitude();
        if magnitude != 0.0 {
            direction.scale(1.0 / magnitude);
        }
        direction
    }

    fn velocity_difference(big: &Self, small: &Self) -> ComplexFloat {
        return ComplexFloat::difference(&big.velocity, &small.velocity)
    }

    fn distance(one: &Self, other: &Self) -> f32 {
        Particle::distance_vector(&one, &other).magnitude()
    }

    fn quadrant(&self) -> u8 {
        return self.position.quadrant();
    }

    fn position_in_grid(&self) -> (usize, usize) {
        self.position.position_in_grid()
    }

    fn sum_force(&mut self, force: &ComplexFloat) {
        if self.anchored {
            return;
        }
        self.force.add(force);
    }

    fn distance_factor(one: &Self, other: &Self, closeness_limit: f32,debug: bool) -> f32 {
        let distance= Particle::distance(&one, &other);
        if distance >= closeness_limit {
            return 0.0;
        }
        if debug {
            println!("Distance between particles: {}. Factor: {}", distance, 1.0 - distance / closeness_limit);
        }
        1.0 - distance / closeness_limit
    }

    fn gravity_force_between_particles(one: &mut Self, other: &mut Self, factor: f32) {
        let mut interaction_force = Particle::distance_vector(&one, &other);
        let distance_magnitude = interaction_force.magnitude();
        if distance_magnitude < 1.0 {
            return;
        }
        interaction_force.scale(factor/(distance_magnitude*distance_magnitude*distance_magnitude));
        one.sum_force(&interaction_force);
        let mut opposite_force = interaction_force;
        opposite_force.inverse();
        other.sum_force(&opposite_force);
    }

    fn gravity_earth(one: &mut Self) {
        if one.anchored {
            return;
        }
        let gravity_force= GRAVITY;
        one.sum_force(&gravity_force);
    }

    fn viscocity_force(one: &mut Self, other: &mut Self, debug: bool){
        if Particle::is_far_away_cartesian(one, other, DENSITY_RADIUS) {
            return;
        }
        let mut viscocity_force : ComplexFloat = Particle::velocity_difference(&other, &one);
        let scale=Particle::distance_factor(one, other, DENSITY_RADIUS, debug);

        viscocity_force.scale(scale*VISCOSITY);

        one.sum_force(&viscocity_force);
        let mut opposite_force = viscocity_force;
        opposite_force.inverse();
        other.sum_force(&opposite_force);
    }

    fn friction_force(one: &mut Self){
        let mut friction_force= one.velocity;
        friction_force.inverse();
        friction_force.scale(1.0/FRICTION_FACTOR);
        one.sum_force(&friction_force);
    }

    fn pressure_force(one: &mut Self, other: &mut Self, debug: bool) {
        let distance_factor: f32=Particle::distance_factor(one, other, DENSITY_RADIUS,debug);
        if distance_factor == 0.0 {
            return;
        }
        let mut pressure_direction:ComplexFloat = Particle::direction_vector(&one, &other);
        if pressure_direction.is_zero() {
            return;
        }
        let particle_cohesion:f32 = COHESION-one.density-other.density;
        let mut pressure_magnitud: f32=distance_factor*particle_cohesion*PRESSURE;

        one.sum_force(&pressure_direction);
        let mut opposite_force = pressure_direction;
        opposite_force.inverse();
        other.sum_force(&opposite_force);
    }

    fn random_force(one: &mut Self) {
        if one.anchored {
            return;
        }
        let mut random_force = ComplexFloat::new(
            (rand::random::<f32>() - 0.5) * RANDOM_FACTOR,
            (rand::random::<f32>() - 0.5) * RANDOM_FACTOR,
        );
        one.sum_force(&random_force);
    }
    fn calculate_velocity(&mut self, debug: bool) {
        const MAX_SPEED: f32 = (Wall::WALL_THICKNESS * 0.4) / TIME_STEP;

        if !self.anchored {
            self.velocity.add_scaled(&self.force, TIME_STEP);
            let speed = self.velocity.magnitude();
            if speed > MAX_SPEED {
                self.velocity.scale(MAX_SPEED / speed);
            }
            if debug {
                println!("Updated velocity: {},{}", self.velocity.rea, self.velocity.ima);
            }
        }
    }

    fn calculate_move(&mut self, debug: bool) {
        if !self.anchored {
            let old_position = self.position;
            self.position.add_scaled(&self.velocity, TIME_STEP);
        }
    }
    fn step(&mut self,debug: bool) {
        self.calculate_velocity(debug);
        self.calculate_move(debug);
        self.density=0.0;
    }

    fn freeze(&mut self) {
        self.velocity = ComplexFloat::new(0.0, 0.0);
        self.force = ComplexFloat::new(0.0, 0.0);
        self.anchored = true;
    }

    fn move_to_position(&mut self, position: ComplexFloat) {
        self.position = position;
    }

    fn displace(&mut self, displacement: ComplexFloat) {
        self.position.add_scaled(&displacement, 1.0);


    }
}

struct Wall {
    position: ComplexFloat
}

impl Wall {
    const WALL_CHARACTER: char = '#';
    const WALL_THICKNESS: f32 = 1.0+MIN_QUANTITY;
    const WALL_RESTITUTION: f32 = 0.5;

    fn new(position: ComplexFloat) -> Self {
        Self { position }
    }

    fn new_from_screen(x_char: usize, y_char: usize) -> Self {
        let x = (x_char as f32)+0.5;
        let y = (y_char as f32)+0.5;
        let position = ComplexFloat::new(x, y);
        Self::new(position)
    }

    fn is_wall_character(c: char) -> bool {
        c == Self::WALL_CHARACTER
    }

    fn wall_force(&self, particle: &mut Particle,debug: bool) ->bool {

        if ComplexFloat::is_far_away(&self.position, &particle.position, Self::WALL_THICKNESS/2.0) {
            return false;
        }
        let mut debugOrError=debug || !ComplexFloat::is_far_away(&self.position, &particle.position, Self::WALL_THICKNESS/4.0);
        if debugOrError {
            println!("Particle near wall at position {},{}", particle.position.rea, particle.position.ima);
            println!("Wall position = {},{}", self.position.rea, self.position.ima);
            println!("Particle values= position=({},{}), velocity=({},{}), force=({},{})",
                particle.position.rea, particle.position.ima,
                particle.velocity.rea, particle.velocity.ima,
                particle.force.rea, particle.force.ima);
        }

        // Calculate the point to put the particle outside
        let Some(point_of_entry) = ComplexFloat::opposite_border_hit_along(&self.position, &particle.position, Self::WALL_THICKNESS,&particle.velocity) else {
        //if no point of entry, just freeze the particle forever
            particle.freeze();
            return true;
        };
        if debugOrError {
            println!("Point of entry = {},{}. Normal = {},{}, Vector = {},{}", point_of_entry.point.rea, point_of_entry.point.ima, point_of_entry.normal.rea, point_of_entry.normal.ima, point_of_entry.vector.rea, point_of_entry.vector.ima);
        }
        //put the particle in the point of entry
        particle.move_to_position(point_of_entry.point);
        //now move the particle slightly outside the wall along the normal
        particle.displace(point_of_entry.normal.scaled(MIN_QUANTITY*2.0));

        //Now bounce the particle with elastic collision
        if ComplexFloat::dot(&particle.velocity, &point_of_entry.normal) < 0.0 {
            particle.velocity.reflect(&point_of_entry.normal, Self::WALL_RESTITUTION);
        }

        //Apply normal force to particle
        let proj = ComplexFloat::dot(&particle.force, &point_of_entry.normal);
        if proj < 0.0 {
            let normal_force = point_of_entry.normal.scaled(-proj);
            if debugOrError {
            println!("Normal force = {},{}", normal_force.rea, normal_force.ima);
            }
            particle.sum_force(&normal_force);
        }

        if debugOrError {
            println!("Particle parameters at end of wall interaction = Force: {},{}. Velocity: {},{}. Position: {},{}", particle.force.rea, particle.force.ima, particle.velocity.rea, particle.velocity.ima, particle.position.rea, particle.position.ima);
        }

        true
    }

    fn position_in_grid(&self) -> (usize, usize) {
        (self.position.rea as usize, self.position.ima as usize)
    }
}
struct ScreenBuffer {
    buffer: Vec<Vec<char>>,
    width: usize,
    height: usize,
}
impl ScreenBuffer {
    fn new(width: usize, height: usize) -> Self {
        Self {
            buffer: vec![vec![' '; width]; height],
            width,
            height
        }
    }

    fn new_from_input(input: &str) -> Self {
        let lines: Vec<&str> = input.lines().collect();
        let height = lines.len();
        let width = lines.iter()
            .map(|line| line.chars().count())
            .max()
            .expect("screen input must contain at least one line");
        let mut buffer = vec![vec![' '; width]; height];
        for (y, line) in lines.iter().rev().enumerate() {
            for (x, c) in line.chars().enumerate() {
                buffer[y][x] = c;
            }
        }
        Self {
            buffer,
            width,
            height
        }
    }

    fn new_walled(width: usize, height: usize) -> Self {
        let mut buffer = vec![vec![' '; width]; height];
        for x in 0..width {
            buffer[0][x] = '#';
            buffer[height - 1][x] = '#';
        }
        for y in 0..height {
            buffer[y][0] = '#';
            buffer[y][width - 1] = '#';
        }
        Self {
            buffer,
            width,
            height
        }
    }

    fn clear(&mut self) {
        for row in &mut self.buffer {
            for cell in row {
                *cell = ' ';
            }
        }
    }

    fn draw(&mut self, x: usize, y: usize, c: char) {
        if y < self.buffer.len() && x < self.buffer[y].len() {
            self.buffer[y][x] = c;
        }
    }

    fn render(&self) {
        for row in self.buffer.iter().rev() {
            for cell in row {
                print!("{}", cell);
            }
            println!();
        }
    }
}

struct ScreenQuadrant {
    quadrants: u8
}

impl ScreenQuadrant {    const UPPERLEFT: u8 = 0b00001;
    const UPPERRIGHT: u8 = 0b00010;
    const LOWERLEFT: u8 = 0b00100;
    const LOWERRIGHT: u8 = 0b01000;
    const CENTER: u8 = 0b10000;
    const MASK: u8 = 0b1111;
    const MAPPING: [char;16] = [
    // 0b00__ (abajo vacío)
    ' ', // 0b0000: vacío
    '\'', // 0b0001: solo arriba-izq (apóstrofo: requiere escape con \)
    '`', // 0b0010: solo arriba-der
    '-', // 0b0011: ambas arriba

    // 0b01__ (solo abajo-izq)
    '.', // 0b0100: solo abajo-izq
    '[', // 0b0101: lado izquierdo
    '/', // 0b0110: diagonal ascendente
    'F', // 0b0111: falta abajo-der

    // 0b10__ (solo abajo-der)
    ',', // 0b1000: solo abajo-der
    '\\', // 0b1001: diagonal descendente (barra invertida: requiere escape con \)
    ']', // 0b1010: lado derecho
    '7', // 0b1011: falta abajo-izq

    // 0b11__ (ambas abajo llenas)
    '_', // 0b1100: ambas abajo
    'L', // 0b1101: falta arriba-der
    'J', // 0b1110: falta arriba-izq
    '@', // 0b1111: las cuatro llenas
     ];
    const CORNERS: [(u8, f32, f32); 4] = [
    (Self::UPPERLEFT,  0.25, 0.75),
    (Self::UPPERRIGHT, 0.75, 0.75),
    (Self::LOWERLEFT,  0.25, 0.25),
    (Self::LOWERRIGHT, 0.75, 0.25),
    ];

    fn new(particles: Vec<Particle>) -> Self {
        let mut new_quadrant:u8 = 0;
        for particle in &particles {
            new_quadrant |= particle.quadrant();
        }
        Self {
            quadrants: new_quadrant
        }
    }

    fn new_from_char(c: char) -> Self {
        let mut quadrants = 0;
        let mut found = false;

        for (i, &ch) in Self::MAPPING.iter().enumerate() {
            if ch == c {
                quadrants |= i as u8;
                found = true;
                break;
            }
        }
        if !found {
            quadrants |= Self::CENTER;
        }


        Self { quadrants }
    }

    fn character(&self) -> char {
        if (self.quadrants & Self::CENTER !=0)&&(self.quadrants & 0b1111==0) {
            return '*';
        }
        let index = (self.quadrants & 0b1111) as usize;
        Self::MAPPING[index]
    }

    fn to_particles(&self, x: usize, y: usize) -> Vec<Particle> {
        let mut particles = vec![];

        if self.quadrants & Self::CENTER != 0 {
            particles.push(Particle::new_static(
                ComplexFloat::new(((x as f32)+0.5), ((y as f32)+0.5)),false
            ));
            return particles;
        }

        for &(flag, dx, dy) in &Self::CORNERS {
            if self.quadrants & flag != 0 {
                let position = ComplexFloat::new(x as f32 + dx, y as f32 + dy);
                particles.push(Particle::new_static(position, false));
            }
        }
        return particles;
    }

}

struct ParticleList{
    particles: Vec<Particle>,
    walls: Vec<Wall>

}
impl ParticleList {
    fn new() -> Self {
        Self {
            particles: vec![],
            walls: vec![]
        }
    }
    fn new_from_screen(screen: &ScreenBuffer) -> Self {
        let mut particles = vec![];
        let mut walls = vec![];
        for (y, row) in screen.buffer.iter().enumerate() {
            for (x, &cell) in row.iter().enumerate() {
                if Wall::is_wall_character(cell) {
                    let this_wall:Wall = Wall::new_from_screen(x, y);
                    walls.push(this_wall);
                    continue;
                }
                let this_quadrant = ScreenQuadrant::new_from_char(cell);
                let mut cell_particles = this_quadrant.to_particles(x, y);

                if cell_particles.len() == 1 {
                    cell_particles[0].original_character = Some(cell);
                }

                particles.extend(cell_particles);
            }
        }
        Self { particles, walls }
    }

    fn add(&mut self, particle: Particle) {
        self.particles.push(particle);
    }
    fn add_new(&mut self, position: ComplexFloat, anchored: bool) {
        let particle = Particle::new(
            position,
            ComplexFloat::zero(),
            ComplexFloat::zero(),
            0.0,
            anchored
        );
        self.add(particle);
    }
    fn get(&self, index: usize) -> Option<&Particle> {
        self.particles.get(index)
    }
    fn len(&self) -> usize {
        self.particles.len()
    }
    fn gravity_force_between_particles_all(&mut self, factor: f32) {
        let len = self.particles.len();
        for i in 0..len {
            for j in (i + 1)..len {
                let (left, right) = self.particles.split_at_mut(j);
                Particle::gravity_force_between_particles(&mut left[i], &mut right[0], factor);
            }
        }
    }

    fn density_all(&mut self, debug: bool) {
        let len = self.particles.len();
        for i in 0..len {
            let mut density = 0.0;
            if debug && !self.particles[i].anchored {
                println!("Initial density for particle {}: {}", i, density);
            }
            for j in 0..len {
                if (Particle::is_far_away_cartesian(&self.particles[i], &self.particles[j], DENSITY_RADIUS)) {
                    continue;
                }
                let distance = Particle::distance(&self.particles[i], &self.particles[j]);
                if distance < DENSITY_RADIUS {
                    density += DENSITY_THRESHOLD - distance / DENSITY_RADIUS;
                    if !self.particles[i].anchored && !self.particles[j].anchored && debug {
                        println!("interaction for particle {}&{}: {}", i, j, density);
                    }
                }
            }
            if !self.particles[i].anchored && debug {
                println!("Final density for particle {}: {}", i, density);
            }
            self.particles[i].density = density;

        }
    }

    fn force_all(&mut self, print: bool) {
        for particle in &mut self.particles {
            if particle.anchored {
                continue;
            }
            particle.force = ComplexFloat::zero();
            Particle::gravity_earth(particle);
            Particle::friction_force(particle);
            Particle::random_force(particle);
        }

        let len = self.particles.len();
        for i in 0..len {
            for j in (i + 1)..len {
                let (left, right) = self.particles.split_at_mut(j);
                if left[i].anchored && right[0].anchored {
                    continue;
                }
                if Particle::is_far_away_cartesian(&left[i], &right[0], DENSITY_RADIUS*1.5) {
                    continue;
                }
                //let debug= !left[i].anchored || !right[0].anchored;
                let debug=false;
                if debug {
                    print!("P{},{}:", i, j);
                }
                Particle::viscocity_force(&mut left[i], &mut right[0], debug);
                Particle::pressure_force(&mut left[i], &mut right[0], debug);
                // Particle::gravity_force_between_particles(&mut left[i], &mut right[0], 0.1);
                if debug {
                    let left_force_rea = left[i].force.rea;
                    let left_force_ima = left[i].force.ima;
                    let right_force_rea = right[0].force.rea;
                    let right_force_ima = right[0].force.ima;
                    if (left_force_ima!=-1.0) || (left_force_rea!=0.0) || (right_force_ima!=-1.0) || (right_force_rea!=0.0) {
                        println!("Final Force for particles  {} and {}: ({}, {}) and ({}, {})", i, j, left_force_rea, left_force_ima, right_force_rea, right_force_ima);
                    }

                }
            }
        }

        //particles with walls
        for particle in &mut self.particles {
            for wall in &self.walls {
                if wall.wall_force(particle, print) {
                    //only 1 wall will interact
                    break;
                }
            }
        }

    }

    fn step_all(&mut self, print: bool) {
        self.density_all(false);
        self.force_all(print);
        if print {
            self.print_all();
        }
        for particle in &mut self.particles {
            particle.step(print);
        }
    }

    fn find_particles_in_grid(&self, x: usize, y: usize) -> Vec<Particle> {
        self.particles.iter().filter(|p| p.position_in_grid() == (x, y)).cloned().collect()
    }


    fn draw(&self, screen: &mut ScreenBuffer) {
        let mut cells = vec![vec![0u8; screen.width]; screen.height];
        let mut original_characters = vec![vec![None; screen.width]; screen.height];

        // Visit each particle once and combine flags for its cell.
        for particle in &self.particles {
            let (x, y) = particle.position_in_grid();

            if x < screen.width && y < screen.height {
                cells[y][x] |= particle.position.quadrant();
                original_characters[y][x] = particle.original_character;
            }
        }

        // Convert each cell's combined flags to a character.
        for (y, row) in cells.iter().enumerate() {
            for (x, &quadrants) in row.iter().enumerate() {
                if quadrants == ScreenQuadrant::CENTER && original_characters[y][x].is_some() {
                    screen.draw(x, y, original_characters[y][x].unwrap());
                    continue;
                }
                let cell = ScreenQuadrant { quadrants };
                screen.draw(x, y, cell.character());
            }
        }

        //draw walls
        for wall in &self.walls {
            let (x, y) = wall.position_in_grid();
            screen.draw(x, y, Wall::WALL_CHARACTER);
        }

        screen.render();
    }
    fn print_all(&mut self) {
        for (i, particle) in self.particles.iter().enumerate() {
            if particle.anchored {
                continue;
            }
            println!("Particle {} position: ({}, {}),Velocity: ({}, {}), Force: ({}, {}), density: {}",
                i + 1,
                particle.position.rea, particle.position.ima,
                particle.velocity.rea, particle.velocity.ima,
                particle.force.rea, particle.force.ima,
                particle.density
            );
        }
    }

    fn any_outside_border(&mut self,screen: &ScreenBuffer,debug: bool) -> bool {
        for particle in &mut self.particles {
            if particle.anchored && (particle.position.rea < 0.0 || particle.position.ima < 0.0
                || particle.position.rea >= screen.width as f32
                || particle.position.ima >= screen.height as f32) {
                    if debug {
                        println!("Particle out bounds: position: {}, {}. Velocity: {}, {}. Force: {}, {}", particle.position.rea, particle.position.ima, particle.velocity.rea, particle.velocity.ima, particle.force.rea, particle.force.ima);
                    }
                    particle.freeze();
                    return true;
            }
        }
        false
    }
}
fn load_screen_input(default: &str, path: Option<&std::path::Path>) -> std::io::Result<String> {
    let input = match path {
        Some(path) => std::fs::read_to_string(path).map_err(|error| {
            std::io::Error::new(error.kind(), format!("Cannot read {}: {error}", path.display()))
        })?,
        None => default.to_owned(),
    };
    if !input.lines().any(|line| !line.is_empty()) {
        return Err(std::io::Error::new(std::io::ErrorKind::InvalidInput, "Screen input is empty"));
    }
    Ok(input)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    const INPUT_SCREEN: &str=
"################################################################################
#                                                                              #
#     HOLA MUNDO COMO ESTAN                          a             B           #
#                               @                                              #
#                              @@@@                                            #
#            ######            @@@@                                            #
#                               @@                                             #
#                                                                              #
#                  CAER CAER CAER            DSFSDFDSF                         #
#                  MUY  MY   MUY        DSFSDFSDF                              #
#                  CAPIDOCAPIDOCAPIO     SDFSDFSD                              #
#                  @./LJTQWERTYUIOPASADSDGDGHHJJKLZXCVCBVBVNM,.'               #
#                                                                              #
#                          ####           ###                                  #
#                                                                              #
#                                                                              #
#                                                                              #
#                                                                              #
#                                                                              #
#                                                                              #
#         *                                                                    #
#                                                                              #
#                                                                              #
#         *         *                                                          #
################################################################################";

const INPUT_SCREEN_LONES: &str=
"

#                                                    a             B
#
#
#
#
#
#
#
#
#
#                                                                              #
#                                                                              #
#                                                                              #
#                                                                              #
#                                                                              #
#                                                                              #
#                                                                              #
#                                                                              #
#                                                     C                        #
#                                                                              #
#      d                   e                                                   #
#               g                                                              #
################################################################################";

const INPUT_SCREEN_LONE_SMALL: &str=
"
 g
























###";


    let mut args = std::env::args_os().skip(1);
    let path = args.next();
    if args.next().is_some() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            "Usage: ascii_fluid [screen-file]",
        ).into());
    }
    let input = load_screen_input(INPUT_SCREEN, path.as_deref().map(std::path::Path::new))?;
    let mut tick:u64=0;
    let mut screen_buffer: ScreenBuffer = ScreenBuffer::new_from_input(&input);
    let mut particles: ParticleList = ParticleList::new_from_screen(&screen_buffer);

    particles.add_new(ComplexFloat { rea: 1.5, ima: 2.0 },false);

    screen_buffer.render();
    thread::sleep(Duration::from_millis(2000));

    loop {
        tick += 1;
        let mut number_particles_outside_border=0;
        let print_tick: bool = tick % DRAWINGSTEP == 0;
        if (print_tick) {
            particles.draw(&mut screen_buffer);
        }
        particles.step_all(false);
        if particles.any_outside_border(&screen_buffer, true) {
            number_particles_outside_border += 1;
            println!("A particle is outside the border!, now there are {} particles outside", number_particles_outside_border);
            // break; // Exit the loop if a particle is outside the border
        }
        if (WAITTICK > 0) {
            thread::sleep(Duration::from_millis(WAITTICK));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn screen_input_defaults_or_loads_an_example_file() {
        assert_eq!(load_screen_input(" a ", None).unwrap(), " a ");
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples/just-one-particle.txt");
        let input = load_screen_input("default", Some(&path)).unwrap();
        assert_eq!(input, std::fs::read_to_string(path).unwrap());
        let screen = ScreenBuffer::new_from_input(&input);
        assert!(screen.width > 0 && screen.height > 0);
    }

    #[test]
    fn screen_input_reports_missing_files_and_empty_input() {
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("examples/nonexistent-screen.txt");
        assert_eq!(load_screen_input("default", Some(&path)).unwrap_err().kind(),
            std::io::ErrorKind::NotFound);
        assert_eq!(load_screen_input("", None).unwrap_err().kind(),
            std::io::ErrorKind::InvalidInput);
    }

    #[test]
    fn density_pressure_is_reduced_only_for_walls() {
        for (anchored, expected) in [(true, 42.75885), (false, 147.75)] {
            let mut lower = Particle::new_static(ComplexFloat::new(0.0, 0.0), anchored);
            let mut upper = Particle::new_static(ComplexFloat::new(0.0, 0.5), false);
            lower.density = 100.0;
            upper.density = 100.0;

            Particle::pressure_force(&mut lower, &mut upper, false);

            assert!((upper.force.ima - expected).abs() < 0.0001);
        }
    }

    #[test]
    fn wall_pressure_keeps_the_exponential_minimum() {
        let mut lower = Particle::new_static(ComplexFloat::new(0.0, 0.0), true);
        let mut upper = Particle::new_static(ComplexFloat::new(0.0, 0.5), false);
        let expected = MIN_WALL_PRESSURE
            * (WALL_PRESSURE_CONCENTRATION_K * 0.5).exp_m1()
            / WALL_PRESSURE_CONCENTRATION_K.exp_m1();

        Particle::pressure_force(&mut lower, &mut upper, false);

        assert!((upper.force.ima - expected).abs() < 0.0001);
    }

    #[test]
    fn input_rows_match_display_and_simulation_coordinates() {
        let input = "a  \n b \n  c";
        let mut screen = ScreenBuffer::new_from_input(input);

        assert_eq!(screen.buffer[0], vec![' ', ' ', 'c']);
        assert_eq!(screen.buffer[2], vec!['a', ' ', ' ']);

        let particles = ParticleList::new_from_screen(&screen);
        let top = particles.particles.iter()
            .find(|particle| particle.original_character == Some('a'))
            .unwrap();
        let bottom = particles.particles.iter()
            .find(|particle| particle.original_character == Some('c'))
            .unwrap();
        assert_eq!(top.position.ima, 2.5);
        assert_eq!(bottom.position.ima, 0.5);

        particles.draw(&mut screen);
        let displayed = screen.buffer.iter().rev()
            .map(|row| row.iter().collect::<String>())
            .collect::<Vec<_>>()
            .join("\n");
        assert_eq!(displayed, input);
    }

    #[test]
    fn input_with_empty_and_uneven_lines_is_padded() {
        let screen = ScreenBuffer::new_from_input("\n\n# a\n#\n######");

        assert_eq!((screen.width, screen.height), (6, 5));
        let displayed = screen.buffer.iter().rev()
            .map(|row| row.iter().collect::<String>())
            .collect::<Vec<_>>()
            .join("\n");
        assert_eq!(displayed, "      \n      \n# a   \n#     \n######");

        let particles = ParticleList::new_from_screen(&screen);
        let particle = particles.particles.iter()
            .find(|particle| particle.original_character == Some('a'))
            .unwrap();
        assert_eq!((particle.position.rea, particle.position.ima), (2.5, 2.5));
    }

    #[test]
    fn letters_mapping() {
        let (x, y) = (3, 5);
        for ch in ScreenQuadrant::MAPPING.into_iter().chain(['#', 'a']) {
            let input = ScreenQuadrant::new_from_char(ch);
            let particles = input.to_particles(x, y);
            let mut quadrants = 0;

            for particle in &particles {
                assert_eq!(particle.position_in_grid(), (x, y), "symbol {ch:?}");
                quadrants |= particle.quadrant();
            }

            let rebuilt = ScreenQuadrant { quadrants };
            let expected = if ch == 'a' { '*' } else { ch };
            assert_eq!(rebuilt.character(), expected, "symbol {ch:?}");
            assert_eq!(ScreenQuadrant::new(particles).character(), expected);

            if ch == 'a' {
                assert_eq!(quadrants, ScreenQuadrant::CENTER);
            }
        }
    }
}