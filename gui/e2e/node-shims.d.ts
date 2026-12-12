declare class Buffer {
  readonly length: number;
  static from(input: string): Buffer;
}

declare module "node:crypto" {
  export function createHash(algorithm: string): {
    update(data: Buffer | string): { digest(encoding: "hex"): string };
  };
}

declare module "node:http" {
  export interface IncomingMessage {
    url?: string;
  }
  export interface ServerResponse {
    writeHead(statusCode: number, headers?: Record<string, string>): void;
    end(body?: string | Buffer): void;
  }
  export interface Server {
    listen(port: number, host: string, cb: () => void): void;
    address(): { port: number } | string | null;
    close(cb: () => void): void;
  }
  export function createServer(handler: (req: IncomingMessage, res: ServerResponse) => void): Server;
}
