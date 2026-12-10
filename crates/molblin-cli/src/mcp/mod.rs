//! Built-in, batch-first MCP server (M4-03).
mod protocol;
mod tools;
pub mod transport;

use clap::{Args, ValueEnum};
use std::{io, net::SocketAddr};

#[derive(Clone, Copy, ValueEnum)]
pub enum Transport {
    Stdio,
    Http,
}

#[derive(Args)]
pub struct McpArgs {
    #[arg(long, default_value = "stdio")]
    pub transport: Transport,
    #[arg(long, default_value = "127.0.0.1:8787", value_name = "SOCKET_ADDR")]
    pub bind: SocketAddr,
}

pub fn run(args: McpArgs) -> crate::Result<()> {
    match args.transport {
        Transport::Stdio => transport::serve_stdio(io::stdin().lock(), io::stdout().lock())?,
        Transport::Http => transport::HttpServer::bind(args.bind)?.run()?,
    }
    Ok(())
}
