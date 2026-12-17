<script setup lang="ts">
type SupplierField = {
  label: string
  value: string
  wide?: boolean
}

type Props = {
  fields: SupplierField[]
  // Fields of the latest order of this material; empty when there are no orders.
  lastOrderFields: SupplierField[]
  isOrdersLoading: boolean
  // True when the orders request failed, so "no orders" is not shown by mistake.
  isOrdersError: boolean
}

const props = defineProps<Props>()

const { t } = useI18n()
</script>

<template>
  <section class="space-y-3 rounded-xl border border-slate-200 bg-white p-4">
    <p class="text-xs font-semibold tracking-[0.12em] text-slate-500 uppercase">
      {{ t('inventory.stock_drawer.sections.supplier') }}
    </p>

    <div class="grid gap-2 sm:grid-cols-2">
      <div
        v-for="field in props.fields"
        :key="field.label"
        :class="['rounded-lg border border-slate-200 bg-slate-50 px-3 py-2', field.wide ? 'sm:col-span-2' : '']"
      >
        <p class="text-[11px] font-semibold tracking-[0.06em] text-slate-500 uppercase">{{ field.label }}</p>
        <p class="mt-1 text-sm text-slate-800">{{ field.value }}</p>
      </div>
    </div>

    <p class="pt-1 text-[11px] font-semibold tracking-[0.06em] text-slate-500 uppercase">
      {{ t('inventory.stock_drawer.last_order.title') }}
    </p>

    <p v-if="props.isOrdersLoading" class="text-sm text-slate-500">
      {{ t('inventory.stock_drawer.last_order.loading') }}
    </p>
    <p v-else-if="props.isOrdersError" class="text-sm text-slate-600">
      {{ t('inventory.stock_drawer.last_order.load_failed') }}
    </p>
    <p v-else-if="props.lastOrderFields.length === 0" class="text-sm text-slate-600">
      {{ t('inventory.stock_drawer.last_order.none') }}
    </p>
    <div v-else class="grid gap-2 sm:grid-cols-2">
      <div
        v-for="field in props.lastOrderFields"
        :key="field.label"
        class="rounded-lg border border-slate-200 bg-slate-50 px-3 py-2"
      >
        <p class="text-[11px] font-semibold tracking-[0.06em] text-slate-500 uppercase">{{ field.label }}</p>
        <p class="mt-1 text-sm text-slate-800">{{ field.value }}</p>
      </div>
    </div>
  </section>
</template>
