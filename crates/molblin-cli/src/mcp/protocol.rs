use super::tools::TOOLS;
use serde_json::{Value, json};

fn error(id: &Value, code: i32, message: &str) -> Value {
    json!({"jsonrpc":"2.0","id":id,"error":{"code":code,"message":message}})
}

pub fn parse_error() -> Value {
    error(&Value::Null, -32700, "Parse error")
}

pub fn dispatch(request: &Value) -> Option<Value> {
    if let Some(batch) = request.as_array() {
        if batch.is_empty() {
            return Some(error(&Value::Null, -32600, "Invalid Request"));
        }
        let replies: Vec<_> = batch.iter().filter_map(single).collect();
        return (!replies.is_empty()).then_some(Value::Array(replies));
    }
    single(request)
}
fn single(req: &Value) -> Option<Value> {
    let id = &req["id"];
    if req["jsonrpc"] != "2.0"
        || !req["method"].is_string()
        || !(id.is_string() || id.is_number() || id.is_null())
    {
        return Some(error(
            if id.is_string() || id.is_number() {
                id
            } else {
                &Value::Null
            },
            -32600,
            "Invalid Request",
        ));
    }
    req.get("id")?;
    let method = req["method"].as_str()?;
    let params = &req["params"];
    if req.get("params").is_some() && !params.is_object() {
        return Some(error(id, -32602, "params must be an object"));
    }
    let result = match method {
        "initialize" => {
            let version = match params["protocolVersion"].as_str() {
                Some("2024-11-05") => "2024-11-05",
                _ => "2025-03-26",
            };
            json!({"protocolVersion":version,"capabilities":{"tools":{"listChanged":false}},"serverInfo":{"name":"molblin","version":env!("CARGO_PKG_VERSION")}})
        }
        "ping" => json!({}),
        "tools/list" => json!({"tools":TOOLS.iter().map(|t|t.descriptor()).collect::<Vec<_>>()}),
        "tools/call" => {
            let Some(tool) = TOOLS
                .iter()
                .find(|t| Some(t.name) == params["name"].as_str())
            else {
                return Some(error(id, -32602, "expected the name of a listed tool"));
            };
            let empty = json!({});
            let args = params.get("arguments").unwrap_or(&empty);
            if !args.is_object() {
                return Some(error(id, -32602, "arguments must be an object"));
            }
            let payload = match std::panic::catch_unwind(|| tool.call(args)) {
                Ok(Ok(payload)) => payload,
                Ok(Err(e)) => json!({"error":e.to_string()}),
                Err(_) => return Some(error(id, -32603, "Internal error")),
            };
            let failed = payload.get("error").is_some();
            let mut content = vec![json!({"type":"text","text":payload.to_string()})];
            if let Some(data) = payload["png_base64"].as_str() {
                content.push(json!({"type":"image","data":data,"mimeType":"image/png"}));
            }
            json!({"content":content,"structuredContent":payload,"isError":failed})
        }
        _ => return Some(error(id, -32601, "Method not found")),
    };
    Some(json!({"jsonrpc":"2.0","id":id,"result":result}))
}
