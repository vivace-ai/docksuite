/**
 * DockSuite — Cloudflare Containers 진입점
 *
 * 역할은 하나다: 들어온 요청을 전부 컨테이너 안의 FastAPI 서버로 넘긴다.
 * 컨테이너를 띄우고, 기동을 기다리고, 안 쓰면 재우는 일을 여기서 한다.
 */

import { DurableObject } from "cloudflare:workers";

/** Dockerfile의 EXPOSE / uvicorn --port 와 반드시 같아야 한다. */
const PORT = 8080;

/**
 * 마지막 요청 뒤 이 시간이 지나면 컨테이너를 재운다.
 * 자는 동안에는 과금되지 않으므로, 비용은 사실상 이 값이 정한다.
 * 짧게 잡으면 싸지지만, 다시 깨울 때 기동 시간(수십 초)을 다시 기다려야 한다.
 */
const INACTIVITY_TIMEOUT_MS = 3 * 60 * 1000;

/**
 * 컨테이너 크기. 'lite'(1/16 vCPU)로는 rdkit이 뜨지도 않는다.
 *   standard-1 : 1/2 vCPU,  4 GiB  — 구조 보기·상호작용 분석만 할 때
 *   standard-2 : 1   vCPU,  6 GiB  — 기본값. 도킹도 되지만 느리다
 *   standard-3 : 2   vCPU,  8 GiB  — 도킹을 자주 쓸 때
 *   standard-4 : 4   vCPU, 12 GiB  — 가장 빠르지만 가장 비싸다
 * 바꾼 뒤에는 아래 DOCKSUITE_WORKERS도 vCPU 수에 맞춰야 한다.
 */
const INSTANCE_TYPE = "standard-2" as const;

/**
 * 도킹에 쓸 프로세스 수. 컨테이너 안에서 os.cpu_count()는 호스트의
 * 코어 수(수십 개)를 돌려주는 일이 많아서, 그대로 두면 1 vCPU 위에
 * 프로세스 수십 개가 떠서 메모리가 터진다. vCPU 수와 같게 못박는다.
 */
const DOCKSUITE_WORKERS = "1";

/**
 * 도킹 탐색량 상한. 화면에서는 32까지 올릴 수 있지만, 탐색량 1마다
 * 실제 탐색 20회가 돌아서 32면 640회다. 1 vCPU에서는 10분이 넘고
 * 그동안 계속 과금된다. 주소를 아는 누구나 호출할 수 있으므로
 * 서버 쪽에서 천장을 둔다. 올리려면 컨테이너 크기부터 키울 것.
 */
const DOCKSUITE_MAX_EXHAUSTIVENESS = "8";

export class DockSuiteContainer extends DurableObject<Env> {
	private starting: Promise<void> | undefined;
	private monitoring: Promise<void> | undefined;

	constructor(ctx: DurableObjectState, env: Env) {
		super(ctx, env);
		const container = ctx.container;
		if (container?.running) {
			// Durable Object만 재시작된 경우: 타이머와 감시를 되살린다.
			void ctx.blockConcurrencyWhile(() =>
				container.setInactivityTimeout(INACTIVITY_TIMEOUT_MS),
			);
			this.observeExit();
		}
	}

	async fetch(request: Request): Promise<Response> {
		// 동시에 들어온 요청이 컨테이너를 각자 띄우지 않도록 기동을 공유한다.
		this.starting ??= this.startAndWaitForPort().finally(() => {
			this.starting = undefined;
		});

		try {
			await this.starting;
		} catch (error) {
			return new Response(
				`컨테이너를 띄우지 못했습니다: ${String(error)}\n` +
					`첫 배포 직후라면 몇 분 뒤에 다시 시도하세요.`,
				{ status: 503, headers: { "content-type": "text/plain; charset=utf-8" } },
			);
		}

		const url = new URL(request.url);
		url.protocol = "http:";
		url.host = "container";
		const forwarded = new Request(url, request);
		forwarded.headers.delete("host");
		return this.ctx.container!.getTcpPort(PORT).fetch(forwarded);
	}

	private async startAndWaitForPort(): Promise<void> {
		const container = this.ctx.container!;

		if (!container.running) {
			container.start({
				image: container.images.base,
				instance: INSTANCE_TYPE,
				// RCSB PDB에서 구조를 내려받아야 하므로 인터넷이 필요하다.
				// false로 두면 구조 불러오기가 전부 실패한다.
				enableInternet: true,
				env: {
					DOCKSUITE_WORKERS,
					DOCKSUITE_MAX_EXHAUSTIVENESS,
				},
			});
		}

		this.observeExit();
		await container.setInactivityTimeout(INACTIVITY_TIMEOUT_MS);

		// start()는 "기동을 요청했다"는 뜻일 뿐, 서버가 떴다는 뜻이 아니다.
		// /health가 200을 줄 때까지 기다린다. 파이썬+rdkit은 기동이 느려서
		// 넉넉히 잡는다 (200ms × 300 = 최대 60초).
		const port = container.getTcpPort(PORT);
		for (let attempt = 0; attempt < 300; attempt++) {
			try {
				const response = await port.fetch("http://container/health", {
					signal: AbortSignal.timeout(2000),
				});
				await response.body?.cancel();
				if (response.ok) return;
			} catch {
				// 아직 포트가 안 열렸을 뿐이다. 다시 찔러 본다.
			}
			await scheduler.wait(200);
		}
		throw new Error(`컨테이너가 ${PORT} 포트에서 준비되지 않았습니다`);
	}

	private observeExit(): void {
		if (this.monitoring) return;
		this.monitoring = this.ctx
			.container!.monitor()
			.then(() => console.log("컨테이너가 정상 종료됨"))
			.catch((error: unknown) => console.error("컨테이너 비정상 종료:", error))
			.finally(() => {
				this.monitoring = undefined;
			});
		this.ctx.waitUntil(this.monitoring);
	}
}

export default {
	async fetch(request: Request, env: Env): Promise<Response> {
		// 모든 요청을 같은 이름의 컨테이너 하나로 보낸다.
		//
		// 이게 중요하다. 스크리닝·도킹 작업 상태를 파이썬 쪽 메모리(dict)에
		// 들고 있어서, 작업을 시작한 요청과 진행률을 묻는 요청이 서로 다른
		// 컨테이너로 가면 "그런 작업 ID가 없습니다"(404)가 난다.
		// 부하 분산을 하려면 작업 상태를 먼저 외부 저장소로 빼야 한다.
		return env.DOCKSUITE_CONTAINER.getByName("docksuite").fetch(request);
	},
} satisfies ExportedHandler<Env>;
