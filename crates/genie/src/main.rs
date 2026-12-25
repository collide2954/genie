#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod app;
mod board;
mod brand;
mod button;
mod card;
mod catalog;
mod chrome;
mod context;
mod escape;
mod export;
mod focus;
mod font;
mod genome;
mod grip;
mod help;
mod hub;
mod icon;
mod image;
mod kept;
mod location;
mod logger;
mod menu;
mod missense;
mod motion;
mod navigator;
mod page;
mod palette;
#[cfg(test)]
mod parity;
mod paths;
mod picture;
mod port;
mod prepare;
mod profile;
mod reading;
mod recent;
mod reference;
mod saved;
mod scene;
#[cfg(test)]
mod scratch;
#[cfg(test)]
#[path = "../../genie-formats/tests/support/server.rs"]
mod server;
mod settings;
mod shortcuts;
#[cfg(test)]
mod site;
mod spare;
mod stripes;
mod style;
mod svg;
#[cfg(test)]
mod sweep;
mod table;
mod theme;
mod tiles;
mod timer;
mod track;
mod track_dialog;
mod update;
mod webpage;
mod workers;

use std::process::ExitCode;

fn main() -> ExitCode {
    logger::install();
    if let Some(folder) = paths::appimage_folder()
        && let Err(error) = std::env::set_current_dir(&folder)
    {
        log::warn!(
            "genie cannot go to the folder {}. {error}",
            folder.display()
        );
    }
    let arguments: Vec<_> = std::env::args_os().skip(1).collect();
    if arguments.first().is_some_and(|first| first == "snapshot") {
        return app::snapshot::command(&arguments[1..]);
    }
    if arguments.first().is_some_and(|first| first == "image") {
        return image::command(&arguments[1..]);
    }
    if arguments.first().is_some_and(|first| first == "page") {
        return page::command(&arguments[1..]);
    }
    if arguments.first().is_some_and(|first| first == "report") {
        return app::report::command(&arguments[1..]);
    }
    match app::run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("{error}");
            ExitCode::FAILURE
        }
    }
}
