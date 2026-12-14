DigiCert RFC 3161 | http://timestamp.digicert.com | SHA-256
在本目录运行 python verify.py（需要 Python 3 和 OpenSSL）。验证时应独立确认 roots.pem 中的信任根，可使用独立可信的 CA 证书集替换其副本。
每份 .tsr 对应同名 .json 的原始字节。JSON 记录相对路径和文件内容的 SHA-256。请勿转换换行或重新格式化。ZIP 是保存这些文件的本地快照。时间戳不覆盖 ZIP 元数据、空目录或文件权限。
.tsq 是原请求，.txt 是响应的可读副本，时间为 UTC。probe.tsq 和 probe.tsr 是单独为 ising_spec/ising_mass.tex 申请的测试凭证，token.der 是其签名令牌。
